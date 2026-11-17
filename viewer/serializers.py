import logging
import math
from pathlib import Path
from urllib.parse import urljoin

import yaml
from django.conf import settings
from django.contrib.auth import get_user_model
from django.contrib.auth.models import User
from django.core.exceptions import ValidationError as DjangoValidationError
from django.core.files.images import get_image_dimensions
from django.db import IntegrityError, transaction
from django.db.models import Count
from django.urls import reverse
from django.utils import timezone
from fragutils.network.decorate import get_3d_vects_for_mol, get_vect_indices_for_mol
from fragutils.network.query import get_full_graph
from rdkit import Chem
from rdkit.Chem import Descriptors
from rest_framework import serializers
from rest_framework.exceptions import PermissionDenied

from api.security import ISPyBSafeQuerySet
from api.utils import draw_mol, validate_tas
from viewer import models

# from viewer.cset_upload import EMPTY_VALUES
from viewer.permissions import authorise_target_write
from viewer.tags import (
    check_observation_groups,
    copy_tag,
    free_upload_name,
    is_appliable,
    new_template_tag,
)
from viewer.target_blog import ImageFetchError, fetch_image
from viewer.target_loader import XTALFORMS_FILE
from viewer.target_set_upload import sanitize_mol
from viewer.utils import get_https_host

logger = logging.getLogger(__name__)

_ISPYB_SAFE_QUERY_SET = ISPyBSafeQuerySet()


class ValidateProjectMixin:
    """Mixin for serializers to check if user is allowed to create objects.

    Requires a 'filter_permissions' member in the corresponding View.
    This is used to navigate to the Project object from the data map
    given to the validate() method.
    """

    def validate(self, data):
        # User must be logged in
        user = self.context['request'].user  # type: ignore [attr-defined]
        if not user or not user.is_authenticated:
            raise serializers.ValidationError("You must be logged in")
        view = self.context['view']  # type: ignore [attr-defined]
        if not hasattr(view, "filter_permissions"):
            raise AttributeError(
                "The view object must define a 'filter_permissions' property"
            )

        # We expect a filter_permissions string (defined in the View) like this...
        #     "compound__project_id"
        # In this example the supplied data map is therefore expected to have a
        # "compound" key (which we extract into a variable called 'base_object_key').
        # We use the 2nd half of the string (which we call 'project_path')
        # to get to the Project object from 'data["compound"]'.
        #
        # If the filter_permissions string has no 2nd half (e.g. it's simply 'project_id')
        # then the data is clearly expected to contain the Project object itself.

        base_object_key, project_path = view.filter_permissions.split('__', 1)
        base_start_obj = data[base_object_key]
        # Assume we're using the base object,
        # but swap it out of there's a project path.
        project_obj = base_start_obj
        if project_path:
            try:
                project_obj = getattr(base_start_obj, project_path)
            except AttributeError as exc:
                # Something's gone wrong trying to lookup the project.
                # Log some 'interesting' contextual information...
                logger.info('context=%s', self.context)  # type: ignore [attr-defined]
                logger.info('data=%s', data)
                logger.info('view=%s', view.__class__.__name__)
                logger.info('view.filter_permissions=%s', view.filter_permissions)
                # Get the object's content and dump it for analysis...
                bso_class_name = base_start_obj.__class__.__name__
                msg = f"There is no Project at '{project_path}' ({view.filter_permissions})"
                logger.error(
                    "%s - base_start_obj=%s vars(base_start_obj)=%s",
                    msg,
                    bso_class_name,
                    vars(base_start_obj),
                )
                raise serializers.ValidationError(msg) from exc
        assert project_obj
        # Now get the proposals from the Project(s)...
        object_proposals = project_obj.values_list('title', flat=True)
        if not object_proposals:
            raise PermissionDenied(
                detail="Authority cannot be granted - the object is not a part of any Project"
            )

        # Now we have the proposals (Project titles) the object belongs to,
        # has the user been associated (in IPSpyB) with any of them?
        # We can always see (GET) objects that are open to the public.
        restrict_public = False if self.context['request'].method == 'GET' else True  # type: ignore [attr-defined]
        if not _ISPYB_SAFE_QUERY_SET.user_is_member_of_any_given_proposals(
            user=user,
            proposals=object_proposals,
            restrict_public_to_membership=restrict_public,
        ):
            raise PermissionDenied(
                detail="Your authority to access this object has not been given"
            )

        # OK if we get here...
        return data


class FileSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.File
        fields = "__all__"


class CompoundIdentifierTypeSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.CompoundIdentifierType
        fields = '__all__'


class CompoundIdentifierSerializer(ValidateProjectMixin, serializers.ModelSerializer):
    class Meta:
        model = models.CompoundIdentifier
        fields = '__all__'


class TargetBlogSerializer(serializers.ModelSerializer):
    """A target's blog card. ``image`` is written as an image upload and
    read back as the URL of its media route (or ``None``). Instead of
    uploading it, the image can be given as ``image_url`` for the backend to
    download (see viewer.target_blog).
    """

    image_url = serializers.URLField(write_only=True, required=False)

    def get_fields(self):
        fields = super().get_fields()
        # A card belongs to the target it was created for.
        if self.instance is not None:
            fields["target"].read_only = True
        return fields

    def validate_target(self, target):
        # Checked here, not in the view, so it happens before validate() can
        # fetch an image_url. Updates are checked by TargetBlogView.
        authorise_target_write(self.context["request"], target)
        return target

    def validate_image(self, image):
        if not image:
            return image
        if image.size > settings.TARGET_BLOG_IMAGE_MAX_BYTES:
            raise serializers.ValidationError(
                f"The image is larger than {settings.TARGET_BLOG_IMAGE_MAX_BYTES} bytes"
            )
        width, height = get_image_dimensions(image)
        max_side = settings.TARGET_BLOG_IMAGE_MAX_SIDE_PX
        if width > max_side or height > max_side:
            raise serializers.ValidationError(
                f"The image is {width}x{height} pixels,"
                f" neither side may be more than {max_side}"
            )
        return image

    def validate(self, attrs):
        image_url = attrs.pop("image_url", None)
        if image_url and attrs.get("image"):
            raise serializers.ValidationError(
                {"image_url": "Give either an image or an image_url, not both"}
            )
        image_field = "image_url" if image_url else "image"

        target = attrs.get("target") or getattr(self.instance, "target", None)
        if (
            (image_url or attrs.get("image"))
            and target is not None
            and not str(target.zip_archive or "").strip()
        ):
            # The image is stored in the target's media directory.
            raise serializers.ValidationError(
                {image_field: "The target has no media directory to store it in"}
            )

        if image_url:
            # Fetched only now, after validate_target() has passed, so only
            # members of the target's proposal can make the backend fetch.
            try:
                fetched = fetch_image(image_url)
                attrs["image"] = self.validate_image(
                    self.fields["image"].run_validation(fetched)
                )
            except ImageFetchError as exc:
                raise serializers.ValidationError({"image_url": str(exc)}) from exc
            except serializers.ValidationError as exc:
                raise serializers.ValidationError({"image_url": exc.detail}) from exc
            except DjangoValidationError as exc:
                # The image check itself raises Django's flavour.
                raise serializers.ValidationError({"image_url": exc.messages}) from exc
        return attrs

    def to_representation(self, instance):
        data = super().to_representation(instance)
        data["image"] = None
        if instance.image:
            data["image"] = urljoin(
                get_https_host(self.context["request"]),
                reverse("get_target_blog_image", args=[instance.pk]),
            )
        return data

    class Meta:
        model = models.TargetBlog
        fields = (
            "id",
            "target",
            "title",
            "published",
            "overview",
            "image",
            "image_url",
            "url",
        )


class TargetSerializer(serializers.ModelSerializer):
    template_protein = serializers.SerializerMethodField()
    zip_archive = serializers.SerializerMethodField()
    metadata = serializers.SerializerMethodField()
    project_title = serializers.CharField(source="project.title", read_only=True)

    def get_template_protein_path(self, experiment_upload) -> Path | None:
        yaml_path = experiment_upload.get_upload_path()

        # and the file itself
        yaml_path = yaml_path.joinpath(XTALFORMS_FILE)
        logger.debug("assemblies path: %s", yaml_path)
        if yaml_path.is_file():
            with open(yaml_path, "r", encoding="utf-8") as file:
                contents = yaml.safe_load(file)
                try:
                    assemblies = contents["assemblies"]
                except KeyError:
                    logger.error("No 'assemblies' section in '%s'", XTALFORMS_FILE)
                    return None

                try:
                    first = list(assemblies.values())[0]
                except IndexError:
                    logger.error("No assemblies in 'assemblies' section")
                    return None

                try:
                    reference = first["reference"]
                except KeyError:
                    logger.error("No assemblies in 'assemblies' section")
                    return None

                ref_path = (
                    Path(settings.TARGET_LOADER_MEDIA_DIRECTORY)
                    .joinpath(experiment_upload.target.zip_archive.name)
                    .joinpath(experiment_upload.upload_data_dir)
                    .joinpath("crystallographic_files")
                    .joinpath(reference)
                    .joinpath(f"{reference}.pdb")
                )
                logger.debug('ref_path: %s', ref_path)
                media_ref_path: Path = Path(settings.MEDIA_ROOT).joinpath(ref_path)
                if media_ref_path.is_file():
                    return ref_path
                else:
                    logger.debug(
                        "Reference pdb file doesn't exist (%s)", media_ref_path
                    )
                    return None
        else:
            logger.error("'%s' missing", XTALFORMS_FILE)
            return None

    def get_template_protein(self, obj):
        # loop through exp uploads from latest to earliest, and try to
        # find template protein
        for exp_upload in models.ExperimentUpload.objects.filter(
            target=obj,
        ).order_by('-commit_datetime'):
            path = self.get_template_protein_path(exp_upload)
            if path is None:
                continue
            else:
                request = self.context.get('request', None)
                if request is not None:
                    return request.build_absolute_uri(
                        Path(settings.MEDIA_URL).joinpath(path)
                    )
                else:
                    return None
        return None

    def get_zip_archive(self, obj):
        # The if-check is because the filefield in target has null=True.
        # Note that this link will not work on local
        if hasattr(obj, 'zip_archive') and obj.zip_archive.name:
            return urljoin(get_https_host(self.context["request"]), obj.zip_archive.url)
        return

    def get_metadata(self, obj):
        if hasattr(obj, 'metadata') and obj.metadata.name:
            return urljoin(get_https_host(self.context["request"]), obj.metadata.url)
        return

    class Meta:
        model = models.Target
        fields = (
            "id",
            "title",
            "display_name",
            "project",
            "project_title",
            "default_squonk_project",
            "template_protein",
            "metadata",
            "zip_archive",
            "upload_status",
            "short_name",
            "long_name",
            "organism",
            "external_url",
            "external_url_display_name",
            "alias_order",
            "settings",
        )
        extra_kwargs = {
            "id": {"read_only": True},
            "title": {"read_only": True},
            "project": {"read_only": True},
            "default_squonk_project": {"read_only": True},
            "template_protein": {"read_only": True},
            "metadata": {"read_only": True},
            "zip_archive": {"read_only": True},
            "upload_status": {"read_only": True},
            "alias_order": {"read_only": False},
            "short_name": {"read_only": False},
            "long_name": {"read_only": False},
            "organism": {"read_only": False},
            "external_url": {"read_only": False},
            "external_url_display_name": {"read_only": False},
            "settings": {"read_only": False},
        }


class CompoundSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.Compound
        fields = (
            "id",
            "inchi",
            "smiles",
            "current_identifier",
            "all_identifiers",
            "project",
            "compound_code",
            "inspirations",
            "description",
            "comments",
        )
        extra_kwargs = {
            "id": {"read_only": True},
            "inchi": {"read_only": True},
            "smiles": {"read_only": True},
            "current_identifier": {"read_only": False},
            "all_identifiers": {"read_only": True},
            "project": {"read_only": True},
            "compound_code": {"read_only": True},
            "inspirations": {"read_only": True},
            "description": {"read_only": True},
            "comments": {"read_only": True},
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # limit the identifiers queryset to only the onses related to this compound
        if self.instance and isinstance(self.instance, models.Compound):
            self.fields[
                'current_identifier'
            ].queryset = self.instance.all_identifiers.all()


class SiteObservationSerializer(serializers.ModelSerializer):
    molecule_protein = serializers.SerializerMethodField()
    protein_code = serializers.SerializerMethodField()
    mw = serializers.SerializerMethodField()
    logp = serializers.SerializerMethodField()
    tpsa = serializers.SerializerMethodField()
    ha = serializers.SerializerMethodField()
    hacc = serializers.SerializerMethodField()
    hdon = serializers.SerializerMethodField()
    rots = serializers.SerializerMethodField()
    rings = serializers.SerializerMethodField()
    velec = serializers.SerializerMethodField()

    def get_molecule_protein(self, obj):
        return obj.experiment.pdb_info.url

    def get_mw(self, obj):
        return round(obj.cmpd.mol_wt, 2)

    def get_logp(self, obj):
        return round(obj.cmpd.mol_log_p, 2)

    def get_tpsa(self, obj):
        return round(obj.cmpd.tpsa, 2)

    def get_ha(self, obj):
        return obj.cmpd.heavy_atom_count

    def get_hacc(self, obj):
        return obj.cmpd.num_h_acceptors

    def get_hdon(self, obj):
        return obj.cmpd.num_h_donors

    def get_rots(self, obj):
        return obj.cmpd.num_rot_bonds

    def get_rings(self, obj):
        return obj.cmpd.ring_count

    def get_velec(self, obj):
        return obj.cmpd.num_val_electrons

    class Meta:
        model = models.SiteObservation
        fields = (
            "id",
            "smiles",
            "cmpd",
            "code",
            # seems that this field is removed
            # "mol_type",
            "molecule_protein",
            "seq_id",
            "chain_id",
            "ligand_mol_file",
            # these seem to be removed as well
            # "x_com",
            # "y_com",
            # "z_com",
            "mw",
            "logp",
            "tpsa",
            "ha",
            "hacc",
            "hdon",
            "rots",
            "rings",
            "velec",
        )


class ActivityPointSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.ActivityPoint
        fields = (
            "id",
            "source",
            "target_id",
            "cmpd_id",
            "activity",
            "units",
            "confidence",
            "operator",
            "internal_id",
        )


class ProjectSerializer(serializers.ModelSerializer):
    # Field name translation (prior to refactoring the Model)
    # 'tas' is the new name for 'title'
    target_access_string = serializers.SerializerMethodField()
    # 'authority' is the (as yet to be implemented) origin of the TAS
    # For now this is fixed at "DIAMOND-ISPYB"
    authority = serializers.SerializerMethodField()
    # 'can_use_squonk' defines whether a user cna use Squonk for the Projetc
    user_can_use_squonk = serializers.SerializerMethodField()

    def get_target_access_string(self, instance):
        return instance.title

    def get_user_can_use_squonk(self, instance):
        # User can use Squonk if there is a user object (i.e. they're authenticated)
        # and ISPyB has the user in the Project
        user = self.context['request'].user
        if (
            not user
            or instance.title not in _ISPYB_SAFE_QUERY_SET.get_proposals_for_user(user)
        ):
            return False
        return True

    def get_authority(self, instance):
        # Don't actually need the instance here.
        # We return a hard-coded string.
        del instance
        return "DIAMOND-ISPYB"

    class Meta:
        model = models.Project
        fields = (
            "id",
            "target_access_string",
            "alias",
            "init_date",
            "authority",
            "open_to_public",
            "user_can_use_squonk",
        )
        extra_kwargs = {
            "id": {"read_only": True},
            "target_access_string": {"read_only": True},
            "init_date": {"read_only": True},
            "open_to_public": {"read_only": True},
        }


class CmpdImageSerializer(serializers.ModelSerializer):
    cmpd_image = serializers.SerializerMethodField()

    def get_cmpd_image(self, obj):
        return draw_mol(obj.smiles, height=125, width=125)

    class Meta:
        model = models.Compound
        fields = ("id", "cmpd_image")


# TODO: this is a tricky one. there's event_map_info in Experiment,
# but this is array_field of files. there's no way to link back to a
# single protein, I can only do target now
class ProtMapInfoSerializer(serializers.ModelSerializer):
    map_data = serializers.SerializerMethodField()

    def get_map_data(self, obj):
        # TODO: this was formerly protein.map_info. based on
        # description in the spec, it seems this is equivalent to
        # event_file in site_observation, but it's binary and not read
        if obj.event_file:
            return open(obj.event_file.path, encoding='utf-8').read()
        else:
            return None

    class Meta:
        model = models.SiteObservation
        fields = ("id", "map_data")


class ProtPDBInfoSerializer(serializers.ModelSerializer):
    pdb_data = serializers.SerializerMethodField()

    def get_pdb_data(self, obj):
        return open(obj.experiment.pdb_info.path, encoding='utf-8').read()

    class Meta:
        model = models.SiteObservation
        fields = ("id", "pdb_data")


class ProtPDBBoundInfoSerializer(serializers.ModelSerializer):
    bound_pdb_data = serializers.SerializerMethodField()
    target = serializers.IntegerField()

    def get_bound_pdb_data(self, obj):
        if obj.bound_file:
            return open(obj.bound_file.path, encoding='utf-8').read()
        else:
            return None

    class Meta:
        model = models.SiteObservation
        fields = ("id", "bound_pdb_data", "target")


class VectorsSerializer(serializers.ModelSerializer):
    vectors = serializers.SerializerMethodField()

    def get_vectors(self, obj):
        ligand_mol_file = obj.get_ligand_mol_file()
        out_data = {}
        if ligand_mol_file:
            try:
                out_data["3d"] = get_3d_vects_for_mol(ligand_mol_file, iso_labels=False)
            # temporary patch
            except IndexError:
                out_data["3d"] = get_3d_vects_for_mol(ligand_mol_file, iso_labels=True)
            out_data["indices"] = get_vect_indices_for_mol(ligand_mol_file)
        return out_data

    class Meta:
        model = models.SiteObservation
        fields = ("id", "vectors")


class MolpropsSerializer(serializers.ModelSerializer):
    props = serializers.SerializerMethodField()

    def get_props(self, obj):
        out_data = {}
        m = sanitize_mol(Chem.MolFromSmiles(obj.smiles))

        out_data["mol_log_p"] = Chem.Crippen.MolLogP(m)
        out_data["mol_wt"] = float(Chem.rdMolDescriptors.CalcExactMolWt(m))
        out_data["heavy_atom_count"] = Chem.Lipinski.HeavyAtomCount(m)
        out_data["heavy_atom_mol_wt"] = float(Descriptors.HeavyAtomMolWt(m))
        out_data["nhoh_count"] = Chem.Lipinski.NHOHCount(m)
        out_data["no_count"] = Chem.Lipinski.NOCount(m)
        out_data["num_h_acceptors"] = Chem.Lipinski.NumHAcceptors(m)
        out_data["num_h_donors"] = Chem.Lipinski.NumHDonors(m)
        out_data["num_het_atoms"] = Chem.Lipinski.NumHeteroatoms(m)
        out_data["num_rot_bonds"] = Chem.Lipinski.NumRotatableBonds(m)
        out_data["num_val_electrons"] = Descriptors.NumValenceElectrons(m)
        out_data["ring_count"] = Chem.Lipinski.RingCount(m)
        out_data["tpsa"] = Chem.rdMolDescriptors.CalcTPSA(m)

        return out_data

    class Meta:
        model = models.Compound
        fields = ("id", "props")


class GraphSerializer(serializers.ModelSerializer):
    graph = serializers.SerializerMethodField()
    graph_choice = settings.NEO4J_QUERY
    graph_auth = settings.NEO4J_AUTH

    def get_graph(self, obj):
        return get_full_graph(
            obj.smiles, self.graph_choice, self.graph_auth, isomericSmiles=True
        )

    class Meta:
        model = models.SiteObservation
        fields = ("id", "graph")


class UserSerializer(serializers.ModelSerializer):
    class Meta:
        model = User
        fields = ('id', 'username', 'email', 'first_name', 'last_name')


class UserRoleSerializer(serializers.ModelSerializer):
    user_count = serializers.IntegerField(source='users.count', read_only=True)

    class Meta:
        model = models.UserRole
        fields = ('id', 'name', 'user_count')


class RoleUsernameSerializer(serializers.ModelSerializer):
    """Username-only view of a User, used by the user_roles 'users' action
    so role membership can be queried without exposing email / real names.
    """

    class Meta:
        model = User
        fields = ('username',)


# GET
class ActionTypeSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.ActionType
        fields = '__all__'


# GET
class SessionProjectReadSerializer(serializers.ModelSerializer):
    target = TargetSerializer(read_only=True)
    project = ProjectSerializer(read_only=True)
    target = TargetSerializer(read_only=True)

    class Meta:
        model = models.SessionProject
        fields = (
            'id',
            'title',
            'init_date',
            'description',
            'target',
            'project',
            'author',
            'tags',
        )


# (POST, PUT, PATCH)
class SessionProjectWriteSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.SessionProject
        fields = '__all__'


# (GET, POST, PUT, PATCH)
class SessionActionsSerializer(serializers.ModelSerializer):
    actions = serializers.JSONField()

    class Meta:
        model = models.SessionActions
        fields = '__all__'


# GET
class SnapshotReadSerializer(serializers.ModelSerializer):
    author = UserSerializer()
    session_project = SessionProjectWriteSerializer()

    class Meta:
        model = models.Snapshot
        fields = (
            'id',
            'type',
            'title',
            'author',
            'description',
            'created',
            'data',
            'session_project',
            'parent',
            'children',
            'additional_info',
        )


# (POST, PUT, PATCH)
class SnapshotWriteSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.Snapshot
        fields = (
            'id',
            'type',
            'title',
            'author',
            'description',
            'created',
            'data',
            'session_project',
            'parent',
            'children',
            'additional_info',
        )


class SnapshotStateSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.Snapshot
        fields = (
            'id',
            'state',
        )


class SnapshotScreenshotSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.SnapshotScreenshot
        fields = '__all__'


# (GET, POST, PUT, PATCH)
class SnapshotActionsSerializer(serializers.ModelSerializer):
    actions = serializers.JSONField()

    class Meta:
        model = models.SnapshotActions
        fields = '__all__'


class ComputedSetSerializer(ValidateProjectMixin, serializers.ModelSerializer):
    class Meta:
        model = models.ComputedSet
        fields = '__all__'


class ComputedSetDownloadSerializer(serializers.ModelSerializer):
    project = serializers.CharField(source='target.project.title', read_only=True)

    class Meta:
        model = models.ComputedSet
        fields = ('id', 'name', 'target', 'project')


class ComputedSetCreateSerializer(serializers.ModelSerializer):
    # id = serializers.IntegerField(read_only=True)
    class Meta:
        model = models.ComputedSet
        fields = ('id',)
        extra_kwargs = {
            "id": {"read_only": True},
        }


# Class for customer Discourse API
class DiscoursePostWriteSerializer(serializers.Serializer):
    category_name = serializers.CharField(max_length=200)
    parent_category_name = serializers.CharField(
        max_length=200, initial=settings.DISCOURSE_PARENT_CATEGORY
    )
    category_colour = serializers.CharField(max_length=10, initial="0088CC")
    category_text_colour = serializers.CharField(max_length=10, initial="FFFFFF")
    post_title = serializers.CharField(max_length=200)
    post_content = serializers.CharField(max_length=2000)
    post_tags = serializers.JSONField()


class DictToCsvSerializer(serializers.Serializer):
    title = serializers.CharField(max_length=200)
    filename = serializers.CharField()
    dict = serializers.DictField()


class TagCategorySerializer(serializers.ModelSerializer):
    class Meta:
        model = models.TagCategory
        fields = '__all__'


class TagTemplateSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.TagTemplate
        fields = '__all__'


class NewTagTemplateField(serializers.ChoiceField):
    """What a new tag is made from, in one list: an ontology template
    ('<template id>') or one of the target's Site and User defined tags
    ('tag:<tag id>'), created by curators from their templates
    (api/target-specific-tags). Shown as the tag's template id.

    On an existing tag the template can't change, the frontend sends it
    back on save.
    """

    TAG_PREFIX = 'tag:'

    def __init__(self, **kwargs):
        # not while the field is set up, ChoiceField reads the choices
        self._loaded = True
        super().__init__(choices=[], **kwargs)
        self._loaded = False

    def _load(self) -> None:
        # on first use, the tags depend on the user
        if self._loaded:
            return
        self._loaded = True
        templates = [
            (str(k.pk), f'{k.category.category}: {k.name}')
            for k in models.TagTemplate.objects.select_related('category')
            if is_appliable(k)
        ]
        view = self.context.get('view')
        tags = models.SiteObservationTag.objects.filter(template__extendable=True)
        # the targets the user sees, all of them when anyone may tag
        # (AUTHENTICATE_UPLOAD off, local development)
        if settings.AUTHENTICATE_UPLOAD:
            if getattr(view, 'queryset', None) is not None and (
                view.queryset.model is models.SiteObservationTag
            ):
                tags = tags.filter(pk__in=view.get_queryset().values('pk'))
            else:
                tags = tags.none()
        tags = tags.select_related('target', 'template__category').order_by(
            'target__title', 'template__category__category', 'upload_name'
        )
        self.choices = templates + [
            (
                f'{self.TAG_PREFIX}{k.pk}',
                f'{k.target.title} {k.template.category.category}: {k.upload_name}',
            )
            for k in tags
        ]

    def _get_choices(self):
        self._load()
        return super()._get_choices()

    choices = property(_get_choices, serializers.ChoiceField._set_choices)

    def iter_options(self):
        self._load()
        return super().iter_options()

    def to_representation(self, value):
        return value.pk

    def to_internal_value(self, data):
        instance = self.parent.instance
        if instance is not None:
            if str(data) != str(instance.template_id):
                self.fail('invalid_choice', input=data)
            return instance.template
        self._load()
        value = super().to_internal_value(str(data))
        if value.startswith(self.TAG_PREFIX):
            return models.SiteObservationTag.objects.get(
                pk=value.removeprefix(self.TAG_PREFIX)
            )
        return models.TagTemplate.objects.get(pk=value)


class SiteObservationTagSerializer(serializers.ModelSerializer):
    # Fields of locked tags (all but Site and User defined) that can't
    # be changed, only site_observations can. The name can't change on
    # any tag
    LOCKED_FIELDS = (
        'short_tag',
        'colour',
        'discourse_url',
        'hidden',
        'additional_info',
        'mol_group',
        'site_definition',
    )

    # Incoming values are dropped without complaint on locked tags: the
    # frontend sends the whole tag on every save with help_text = tag name, user = whoever
    # saves and create_date
    IGNORED_ON_LOCKED = ('help_text', 'user', 'create_date')

    @staticmethod
    def _same_value(new, current) -> bool:
        # related objects compare by pk, frontend echoes ids back
        return getattr(new, 'pk', new) == getattr(current, 'pk', current)

    site_observations = serializers.PrimaryKeyRelatedField(
        many=True, queryset=models.SiteObservation.objects.all()
    )
    template = NewTagTemplateField(required=False)
    is_hit = serializers.SerializerMethodField()
    is_locked = serializers.SerializerMethodField()

    def get_is_hit(self, obj) -> bool:
        return obj.tag_category.is_hit

    def get_is_locked(self, obj) -> bool:
        return obj.is_locked

    def to_representation(self, instance):
        data = super().to_representation(instance)
        # the category lives in the template, shown for the frontend
        data['category'] = instance.template.category_id
        return data

    def _fixed_fields(self) -> tuple[dict, tuple[str, ...]]:
        """Fields that can't be changed on the instance, with their current
        values, and the fields whose incoming values are ignored.
        """
        instance = self.instance
        fixed = {
            'target': instance.target,
            'template': instance.template,
            # names are set at creation, tags made from a tag share them
            'tag': instance.tag,
        }
        if instance.is_locked:
            for field in self.LOCKED_FIELDS:
                fixed[field] = getattr(instance, field)
            return fixed, self.IGNORED_ON_LOCKED
        if instance.is_site:
            # the definition can change, it stays a site
            return fixed, ()
        # user tag, can't become a site either
        fixed['site_definition'] = instance.site_definition
        return fixed, ()

    def validate_site_definition(self, value):
        if value is None:
            return value
        msg = 'Expected a non-empty list like [{"chain": "A", "residues": [101, 102]}]'
        if not isinstance(value, list) or not value:
            raise serializers.ValidationError(msg)
        for chain in value:
            if (
                not isinstance(chain, dict)
                or not isinstance(chain.get('chain'), str)
                or not isinstance(chain.get('residues'), list)
                or not chain['residues']
                or not all(isinstance(k, int) for k in chain['residues'])
            ):
                raise serializers.ValidationError(msg)
        return value

    def validate_observations(self, target, so_tag, site_observations) -> None:
        if not site_observations:
            return
        pks = {k.pk for k in site_observations}
        on_target = set(
            models.SiteObservation.filter_manager.by_target(target)
            .filter(pk__in=pks)
            .values_list('pk', flat=True)
        )
        if pks - on_target:
            raise serializers.ValidationError(
                {
                    'site_observations': 'Observations not in target'
                    + f' {target.title}: {sorted(pks - on_target)}'
                }
            )
        errors = check_observation_groups(so_tag, site_observations)
        if errors:
            raise serializers.ValidationError({'site_observations': errors})

    def _new_tag(self, data) -> models.SiteObservationTag:
        """Unsaved tag a POST creates: the target's tag from an ontology
        template, or a new tag from one of its Site and User defined tags,
        a copy of it. Other incoming fields are ignored.
        """
        template = data.get('template')
        target = data['target']
        if template is None:
            raise serializers.ValidationError({'template': 'This field is required.'})
        if isinstance(template, models.SiteObservationTag):
            if template.target != target:
                raise serializers.ValidationError(
                    {'template': f'Not a tag of target {target.title}'}
                )
            user = self.context['request'].user
            return copy_tag(template, user if user.is_authenticated else None)
        if models.SiteObservationTag.objects.filter(
            target=target, template=template, upload_name=template.name
        ).exists():
            raise serializers.ValidationError(
                {
                    'template': f"Target {target.title} already has this tag,"
                    + ' change its observations instead'
                }
            )
        return new_template_tag(target, template)

    def validate(self, data):
        data = super().validate(data)
        if self.instance is None:
            so_tag = self._new_tag(data)
            data = {
                'new_tag': so_tag,
                'site_observations': data.get('site_observations', []),
            }
        else:
            fixed, ignored = self._fixed_fields()
            for field in ignored:
                data.pop(field, None)
            for field, current in fixed.items():
                if field in data and not self._same_value(data[field], current):
                    raise serializers.ValidationError(
                        {field: 'This field cannot be changed on this tag'}
                    )
                data.pop(field, None)
            so_tag = self.instance
            if so_tag.is_site:
                if 'site_definition' in data and not data['site_definition']:
                    raise serializers.ValidationError(
                        {'site_definition': 'Site tags need a site definition'}
                    )

        if 'site_observations' in data:
            self.validate_observations(so_tag.target, so_tag, data['site_observations'])

        return data

    def create(self, validated_data):
        so_tag = validated_data['new_tag']
        with transaction.atomic():
            so_tag.save()
            so_tag.site_observations.add(*validated_data['site_observations'])
        return so_tag

    class Meta:
        model = models.SiteObservationTag
        fields = '__all__'
        read_only_fields = ('upload_name', 'tag_prefix')
        # a new tag takes its name from the template
        extra_kwargs = {'tag': {'required': False}}
        # unique (target, template, upload_name) would make the template
        # required, new tags get a free upload_name (_new_tag)
        validators: list = []


class TargetSpecificTagSerializer(SiteObservationTagSerializer):
    """Curators' Site and User defined tags, created from the extendable
    templates (api/target-specific-tags). They are the templates of the
    target's Site and User defined tags.
    """

    # created from the extendable templates only
    template = serializers.PrimaryKeyRelatedField(
        queryset=models.TagTemplate.objects.filter(extendable=True)
    )

    def _new_tag(self, data) -> models.SiteObservationTag:
        template = data['template']
        if not data.get('tag'):
            raise serializers.ValidationError({'tag': 'This field is required.'})
        if template.is_site:
            if not data.get('site_definition'):
                raise serializers.ValidationError(
                    {'site_definition': 'Site tags need a site definition'}
                )
            data['short_tag'] = data['tag']
        elif data.get('site_definition'):
            raise serializers.ValidationError(
                {'site_definition': 'Only Site tags have a site definition'}
            )
        authorise_target_write(self.context['request'], data['target'])
        so_tag = models.SiteObservationTag(
            **{k: v for k, v in data.items() if k != 'site_observations'}
        )
        # names can repeat (two sites called 'Active site'), the
        # upload_name is numbered to tell them apart
        so_tag.upload_name = free_upload_name(so_tag.target, template, so_tag.tag)
        return so_tag


class TagObservationsSerializer(serializers.Serializer):
    """Payload for adding/removing observations to/from a tag."""

    site_observations = serializers.PrimaryKeyRelatedField(
        many=True, queryset=models.SiteObservation.objects.all()
    )


class DownloadStructuresSerializer(serializers.Serializer):
    target_name = serializers.CharField(max_length=200, default=None, allow_blank=True)
    target_access_string = serializers.CharField(
        max_length=200, default=None, allow_blank=True
    )
    proteins = serializers.CharField(max_length=5000, default='', allow_blank=True)
    # Umbrella flag: when True it enables all the individual aligned-structure
    # file types below (apo_file ... smiles_info). Kept for backwards
    # compatibility with the current frontend; new clients can instead set any
    # of the individual flags to download a single file type.
    all_aligned_structures = serializers.BooleanField(default=False)
    # Individual aligned-structure file types (previously bundled under
    # all_aligned_structures). Each defaults to False; the effective value is
    # OR-ed with all_aligned_structures in get_download_params().
    apo_file = serializers.BooleanField(default=False)
    bound_file = serializers.BooleanField(default=False)
    apo_solv_file = serializers.BooleanField(default=False)
    apo_desolv_file = serializers.BooleanField(default=False)
    ligand_pdb = serializers.BooleanField(default=False)
    ligand_sdf = serializers.BooleanField(default=False)
    ligand_smiles = serializers.BooleanField(default=False)
    sdf_info = serializers.BooleanField(default=False)
    smiles_info = serializers.BooleanField(default=False)
    pdb_info = serializers.BooleanField(default=False)
    cif_info = serializers.BooleanField(default=False)
    mtz_info = serializers.BooleanField(default=False)
    diff_file = serializers.BooleanField(default=False)
    event_file = serializers.BooleanField(default=False)
    sigmaa_file = serializers.BooleanField(default=False)
    map_info = serializers.BooleanField(default=False)
    single_sdf_file = serializers.BooleanField(default=False)
    metadata_info = serializers.BooleanField(default=False)
    trans_matrix_info = serializers.BooleanField(default=False)
    compound_sets = serializers.BooleanField(default=True)
    soakdb_files = serializers.BooleanField(default=True)
    # Default-included file groups. Each defaults to True so the existing
    # frontend (which doesn't send them) keeps getting them; set False to
    # exclude that group from the download.
    yaml_files = serializers.BooleanField(default=True)
    extra_files = serializers.BooleanField(default=True)
    pymol_scripts = serializers.BooleanField(default=True)
    readme = serializers.BooleanField(default=True)
    static_link = serializers.BooleanField(default=False)
    file_url = serializers.CharField(max_length=200, default='', allow_blank=True)
    use_zip = serializers.BooleanField(default=False, label='Use ZIP format (slower)')
    include_virtual_observations = serializers.BooleanField(default=False)


# Start of Serializers for Squonk Jobs
# (GET)
class JobFileTransferReadSerializer(ValidateProjectMixin, serializers.ModelSerializer):
    class Meta:
        model = models.JobFileTransfer
        fields = '__all__'


# (POST, PUT, PATCH)
class JobFileTransferWriteSerializer(ValidateProjectMixin, serializers.ModelSerializer):
    class Meta:
        model = models.JobFileTransfer
        fields = ("snapshot", "target", "squonk_project", "proteins", "compounds")


# (GET)
class JobRequestReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.JobRequest
        fields = '__all__'


# (POST, PUT, PATCH)
class JobRequestWriteSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.JobRequest
        fields = (
            "squonk_job_name",
            "snapshot",
            "target",
            "squonk_project",
            "squonk_job_spec",
        )


class JobCallBackReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.JobRequest
        fields = (
            "job_status",
            "job_status_datetime",
            "squonk_job_name",
            "squonk_job_spec",
            "upload_status",
        )


class JobCallBackWriteSerializer(serializers.ModelSerializer):
    SQUONK_STATUS = ['PENDING', 'STARTED', 'SUCCESS', 'FAILURE', 'RETRY', 'REVOKED']
    job_status = serializers.ChoiceField(choices=SQUONK_STATUS, default="PENDING")
    state_transition_time = serializers.DateTimeField(source='job_status_datetime')

    class Meta:
        model = models.JobRequest
        fields = ("job_status", "state_transition_time")


class JobAccessReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.JobRequest
        fields = '__all__'


class TargetExperimentReadSerializer(ValidateProjectMixin, serializers.ModelSerializer):
    tarball = serializers.SerializerMethodField()
    target_name = serializers.CharField()
    proposal_number = serializers.CharField()
    committer_name = serializers.CharField()

    def get_tarball(self, obj):
        request = self.context.get('request')
        path = (
            Path(settings.MEDIA_URL)
            .joinpath(settings.TARGET_LOADER_MEDIA_DIRECTORY)
            .joinpath(obj.target.zip_archive.name)
            .joinpath(obj.file.name)
        )
        if request:
            return request.build_absolute_uri(path)
        else:
            return None

    class Meta:
        model = models.ExperimentUpload
        fields = (
            'target',
            'target_name',
            'project',
            'proposal_number',
            'tarball',
            'commit_datetime',
            'committer',
            'committer_name',
            'task_id',
            'neighbourhood_transforms',
            'conformer_site_transforms',
            'reference_structure_transforms',
            'upload_data_dir',
            'upload_version',
            'data_version_major',
            'data_version_minor',
        )


class TargetExperimentWriteSerializer(serializers.ModelSerializer):
    target_access_string = serializers.CharField(label='Target Access String')
    file = serializers.FileField()
    sha256checksum = serializers.CharField(required=False)
    # Optional completed compound-curation spreadsheet resolving the conflicts
    # the validation step flagged; the loader applies it (or fails safe).
    curation_file = serializers.FileField(required=False)

    def validate(self, data):
        """Verify TAS is correctly formed."""
        success, error_msg = validate_tas(data['target_access_string'])
        if not success:
            raise serializers.ValidationError({"target_access_string": error_msg})
        return data

    class Meta:
        model = models.ExperimentUpload
        fields = ('target_access_string', 'file', 'sha256checksum', 'curation_file')


class TargetExperimentValidateSerializer(serializers.ModelSerializer):
    target_access_string = serializers.CharField(label='Target Access String')
    data_version = serializers.CharField(required=False)
    target_name = serializers.CharField(required=False)
    upload_version = serializers.CharField(required=False)
    # Optional pre-flight compound reconciliation: the uploader may send the
    # incoming compounds (extracted from meta_aligner.yaml) so the backend can
    # flag any that conflict with existing rows before the (large) upload. Sent
    # as JSON; absent for the legacy form-encoded callers.
    compounds = serializers.ListField(child=serializers.DictField(), required=False)
    # Optional base64 of a completed compound-curation spreadsheet on a re-run:
    # the backend applies the decisions and re-checks so a resolved re-run passes.
    curation_file = serializers.CharField(required=False, allow_blank=True)

    def validate(self, data):
        """Verify TAS is correctly formed."""
        success, error_msg = validate_tas(data['target_access_string'])
        if not success:
            raise serializers.ValidationError({"target_access_string": error_msg})
        return data

    class Meta:
        model = models.ExperimentUpload
        fields = (
            'target_access_string',
            'data_version',
            'target_name',
            'upload_version',
            'compounds',
            'curation_file',
        )


class TargetExperimentDownloadSerializer(serializers.ModelSerializer):
    filename = serializers.CharField()

    class Meta:
        model = models.ExperimentUpload
        fields = (
            'project',
            'target',
            'filename',
        )


class JobOverrideReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.JobOverride
        fields = '__all__'


class JobOverrideWriteSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.JobOverride
        fields = ('override',)


class SiteObservationReadSerializer(serializers.ModelSerializer):
    compound_code = serializers.StringRelatedField()
    prefix_tooltip = serializers.StringRelatedField()

    class Meta:
        model = models.SiteObservation
        fields = '__all__'


class SiteObservationIDSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.SiteObservation
        fields = ('id',)


class CanonSiteReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.CanonSite
        fields = '__all__'


class ExperimentReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.Experiment
        fields = '__all__'

    def to_representation(self, instance):
        # SoakDB-sourced float fields (e.g. resolution/refinement metrics) can
        # hold NaN/inf, which DRF's strict JSON renderer refuses to encode
        # ("Out of range float values are not JSON compliant"), 500ing the
        # endpoint. Map any non-finite float to null so we emit valid JSON.
        # See ticket #939.
        ret = super().to_representation(instance)
        for key, value in ret.items():
            if isinstance(value, float) and not math.isfinite(value):
                ret[key] = None
        return ret


class CanonSiteConfReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.CanonSiteConf
        fields = '__all__'


class XtalformSiteReadSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.XtalformSite
        fields = '__all__'


class PoseSerializer(ValidateProjectMixin, serializers.ModelSerializer):
    site_observations = serializers.PrimaryKeyRelatedField(
        many=True,
        queryset=models.SiteObservation.objects.all(),
    )
    main_site_observation = serializers.PrimaryKeyRelatedField(
        required=False, default=None, queryset=models.SiteObservation.objects.all()
    )
    main_site_observation_cmpd_code = serializers.SerializerMethodField()

    def get_main_site_observation_cmpd_code(self, obj):
        return obj.main_site_observation.cmpd.compound_code

    def update_pose_main_observation(self, main_obvs):
        if main_obvs.pose.site_observations.count() == 1:
            main_obvs.pose.delete()

    def remove_empty_poses(self, pose):
        # fmt: off
        empty_poses = models.Pose.objects.filter(
            canon_site=pose.canon_site,
            compound=pose.compound,
        ).annotate(
            num_obvs=Count('site_observations'),
        ).filter(
            num_obvs=0,
        )
        # fmt: on
        logger.debug('empty_poses: %s', empty_poses)
        empty_poses.delete()

    def create(self, validated_data):
        logger.debug('validated_data: %s', validated_data)
        try:
            with transaction.atomic():
                # only situation with suggested main being a main in
                # other pose is when it's the only observation in
                # pose, the other cases must have been caught by
                # validation
                self.update_pose_main_observation(
                    validated_data['main_site_observation']
                )
                pose = super().create(validated_data)
                self.remove_empty_poses(pose)
                return pose

        except IntegrityError as exc:
            raise serializers.ValidationError({'errors': exc.args[0]})

    def update(self, instance, validated_data):
        logger.debug('validated_data: %s', validated_data)

        try:
            with transaction.atomic():
                # TODO: func here to release the main
                pose = super().update(instance, validated_data)
                pose.save()
                self.remove_empty_poses(pose)
                return pose

        except IntegrityError as exc:
            raise serializers.ValidationError({'errors': exc.args[0]})

    def validate(self, data):
        """Validate data sent to create or update pose.

        First look at the main_site_observation. If this is not set,
        try to find a suitable one from the list of observations. If
        is given, check if it already isn't a main observation to some
        othe pose.

        Then check observation and make sure that:
        - they have the same canon_site and compound as the pose being created
        - the pose they're being removed from is deleted when empty

        """
        logger.info('+ validate data: %s', data)

        data = super().validate(data)

        template = (
            "Site observation {} cannot be assigned to pose because "
            + "pose's {} ({}) doesn't match with observation's ({})"
        )

        messages: dict[str, list[str]] = {
            'site_observations': [],
            'main_site_observation': [],
        }
        validated_observations = []

        # populate data struct with missing attributes but only when
        # they're missing, not simply undefined. not sure why the
        # serializer isn't doing this here
        instance = getattr(self, 'instance', None)
        if 'site_observations' not in data.keys():
            data['site_observations'] = (
                instance.site_observations.all() if instance else []
            )
        if 'main_site_observation' not in data.keys():
            data['main_site_observation'] = (
                instance.main_site_observation if instance else None
            )
        if 'compound' not in data.keys():
            data['compound'] = instance.compound if instance else None
        if 'canon_site' not in data.keys():
            data['canon_site'] = instance.canon_site if instance else None

        if not data['site_observations']:
            if hasattr(self, 'instance'):
                messages['site_observations'].append(
                    'Cannot remove all site observations from pose'
                )
            else:
                messages['site_observations'].append('Cannot create empty pose')

        if data['main_site_observation']:
            logger.debug('main observation given, trying to set one')
            main_pose = getattr(data['main_site_observation'], 'main_pose', None)
            if (
                main_pose
                and main_pose != instance
                and main_pose.site_observations.count() > 1
            ):
                # checking length, because if single observation in
                # pose, it would leave an empty pose which will be
                # deleted. otherwise don't allow setting main
                messages['main_site_observation'].append(
                    'Requested main_site_observation already the main observation '
                    + f'in pose {main_pose.display_name}'
                )

        for so in data['site_observations']:
            all_good = True

            # only try to set one if not given in request data
            if not data['main_site_observation']:
                logger.debug('no main observation given, trying to find one')
                if not hasattr(so, 'main_pose'):
                    data['main_site_observation'] = so

            logger.debug('processing observation: %s', so)
            if so.canon_site_conf.canon_site != data['canon_site']:
                all_good = False
                messages['site_observations'].append(
                    template.format(
                        so.code,
                        'canonical site',
                        data['canon_site'].name,
                        so.canon_site_conf.canon_site.name,
                    )
                )
            if so.cmpd != data['compound']:
                all_good = False
                messages['site_observations'].append(
                    template.format(
                        so.code,
                        'compound',
                        data['compound'].compound_code,
                        so.cmpd.compound_code,
                    )
                )
            logger.debug('accumulated messages: %s', messages)
            if all_good:
                validated_observations.append(so)

        # did we get main observaton?
        if not data['main_site_observation']:
            messages['main_site_observation'].append(
                'No suitable observation found to set as main_site_observation'
            )

        if any(messages.values()):
            raise serializers.ValidationError(messages)
        else:
            data['site_observations'] = validated_observations
            return data

    class Meta:
        model = models.Pose
        fields = (
            'id',
            'display_name',
            'canon_site',
            'compound',
            'main_site_observation',
            'site_observations',
            'main_site_observation_cmpd_code',
        )


class MetadataUploadSerializer(serializers.Serializer):
    filename = serializers.FileField()
    target = serializers.CharField()
    target_access_string = serializers.CharField()


class SiteObservationQualityStatusSerializer(serializers.ModelSerializer):
    username = serializers.CharField(read_only=True)
    first_name = serializers.CharField(read_only=True)
    last_name = serializers.CharField(read_only=True)

    class Meta:
        model = models.SiteObservationQualityStatus
        fields = '__all__'
        extra_kwargs = {
            "auto_assigned": {"read_only": True},
            "timestamp": {"read_only": True},
            "user": {"read_only": True},
            "username": {"read_only": True},
            "first_name": {"read_only": True},
            "last_name": {"read_only": True},
        }

    def create(self, validated_data):
        logger.debug('validated_data: %s', validated_data)
        user = self.context["request"].user

        # fragalysis has its own anonymous user
        if user.is_anonymous:
            user = get_user_model().objects.get(pk=settings.ANONYMOUS_USER)

        validated_data["user"] = user
        instance = super().create(validated_data)
        return self._with_annotations(instance)

    def update(self, instance, validated_data):
        updatable_fields = {
            "comment",
        }

        # no update if auto assigned
        if instance.auto_assigned:
            return super().update(instance, {})

        # update only allowed for users who created the status
        if self.context["user"] != instance.user:
            return super().update(instance, {})

        for field in set(validated_data.keys()).difference(updatable_fields):
            validated_data.pop(field, None)

        instance = super().update(instance, validated_data)
        return self._with_annotations(instance)

    def _with_annotations(self, instance):
        return self.Meta.model.filter_manager.annotated_qs().get(pk=instance.pk)


class AssayDataUploadSerializer(serializers.Serializer):
    filename = serializers.FileField()
    target = serializers.CharField()
    target_access_string = serializers.CharField()
    identifier_column = serializers.CharField()
    identifier_type = serializers.ChoiceField(
        choices=[
            ('experiment', 'Experiment'),
            ('compound', 'Compound'),
            (
                'site_observation',
                'Site observation',
            ),
        ]
    )
    header_contains_data_types = serializers.BooleanField(default=False)


class StructureFilterSerializer(serializers.Serializer):
    target = serializers.CharField()
    target_access_string = serializers.CharField()
    query = serializers.CharField()
    is_substructure = serializers.BooleanField(default=True)
    is_smarts = serializers.BooleanField(default=False)
    use_chirality = serializers.BooleanField(default=False)
    structure_type = serializers.ChoiceField(
        choices=[
            ('compound', 'Compound'),
            (
                'site_observation',
                'Site observation',
            ),
        ]
    )


class ActivityResultSerializer(serializers.ModelSerializer):
    target_name = serializers.CharField()
    property_name = serializers.CharField()
    unit = serializers.CharField()

    class Meta:
        model = models.Result
        fields = '__all__'


class AssayDataCurationSerializer(serializers.ModelSerializer):
    target_access_string = serializers.ChoiceField(choices=[], required=False)
    upload_file_name = serializers.ChoiceField(
        choices=[], required=False, label='Upload batch'
    )
    column = serializers.ChoiceField(choices=[], required=False)
    new_data_type = serializers.ChoiceField(choices=[], required=False)

    class Meta:
        # model = models.ResultUpload
        model = models.ComputedSet
        fields = (
            'target_access_string',
            'submitted_sdf',
            'upload_datetime',
            'owner_user',
            'upload_file_name',
            'column',
            'new_data_type',
        )
        extra_kwargs = {
            "submitted_sdf": {"read_only": True, 'label': 'Uploaded file'},
            "upload_datetime": {"read_only": True},
            "owner_user": {"read_only": True},
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        logger.debug('self: %s', self)
        logger.debug('self.context: %s', self.context)
        logger.debug('self.context.request: %s', self.context.get('request', None))
        logger.debug('self.context.request.user: %s', self.context['request'].user)

        user = self.context['request'].user
        # I don't need to do this here, do I? This happens in the view
        if user.pk is None or settings.DEPLOYMENT_MODE == 'DEVELOPMENT':
            targets = models.Target.objects.all()
        else:
            proposals = _ISPYB_SAFE_QUERY_SET.get_proposals_for_user(
                user, restrict_public_to_membership=True
            )
            targets = models.Target.objects.filter(project__title__in=proposals)

        # uploads = models.ResultUpload.objects.filter(target__in=targets)
        uploads = models.ComputedSet.objects.filter(
            target__in=targets,
            # limit only to assay uploads
            # potential TODO:  possibly not the best solution
            name__isnull=True,
        )
        logger.debug('uploads: %s', uploads)
        self.fields['upload_file_name'].choices = [
            (f.pk, f'{f.target.title}:: {Path(f.submitted_sdf.name).name}')
            for f in uploads
        ]

        columns = models.ResultProperty.objects.filter(
            # pk__in=models.Result.objects.filter(result_upload__in=uploads).values(
            pk__in=models.Result.objects.filter(computed_set__in=uploads).values(
                'result_property'
            ),
        )

        self.fields['column'].choices = [(f.pk, f.result_property) for f in columns]

        self.fields['new_data_type'].choices = [
            k.data_type for k in models.ResultValueDataType.objects.all()
        ]

        self.fields['target_access_string'].choices = [
            k.title for k in models.Project.objects.all()
        ]


class ResultPropertySerializer(serializers.ModelSerializer):
    class Meta:
        model = models.ResultProperty
        fields = '__all__'


class PlotDataSerializer(serializers.ModelSerializer):
    author = UserSerializer(read_only=True)

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        request = self.context.get('request')
        if request and request.method in ['PUT', 'PATCH']:
            self.fields['target'].read_only = True
            self.fields['project'].read_only = True

    def create(self, validated_data):
        logger.debug('validated_data: %s', validated_data)
        user = self.context["request"].user

        # fragalysis has its own anonymous user
        if user.is_anonymous:
            user = get_user_model().objects.get(pk=settings.ANONYMOUS_USER)

        validated_data["author"] = user
        return super().create(validated_data)

    def update(self, instance, validated_data):
        user = self.context["request"].user

        if user.is_anonymous:
            user = get_user_model().objects.get(pk=settings.ANONYMOUS_USER)

        validated_data["author"] = user
        validated_data["upload_time"] = timezone.now()

        return super().update(instance, validated_data)

    class Meta:
        model = models.PlotData
        fields = '__all__'
        extra_kwargs = {
            "author": {"read_only": True},
            "username": {"read_only": True},
            "email": {"read_only": True},
            "first_name": {"read_only": True},
            "last_name": {"read_only": True},
            "upload_time": {"read_only": True},
        }


class ComputedInspirationSerializer(serializers.ModelSerializer):
    class Meta:
        model = models.ComputedInspiration
        fields = '__all__'
