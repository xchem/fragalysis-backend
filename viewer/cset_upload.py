import ast
import datetime
import logging
import math
import os
import re
import shutil
import uuid
import zipfile
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from dateutil.parser import parse
from django.conf import settings
from django.core.exceptions import ValidationError
from django.core.files.base import ContentFile
from django.core.files.storage import default_storage
from django.core.validators import validate_email
from django.db import IntegrityError, transaction
from django.db.models import F
from openpyxl.utils import get_column_letter
from rdkit import Chem

from viewer.models import (
    CanonSite,
    Compound,
    ComputedInspiration,
    ComputedSet,
    ComputedSetSubmitter,
    Pose,
    Result,
    ResultProperty,
    ResultValueDataType,
    SiteObservation,
    Target,
    User,
)
from viewer.utils import (
    add_props_to_sdf_molecule,
    alphanumerator,
    is_url,
    set_directory_permissions,
    word_count,
)

from .sdf_check import add_warning
from .tags import DESIGN_TAG_FIELDS, TagManager
from .target_loader import assign_observation_quality_status

logger = logging.getLogger(__name__)


EMPTY_VALUES = (
    "nan",
    "",
    None,
    np.nan,
)


HEADER_MOL_FIELDS = (
    "ref_url",
    "method",
    "submitter_name",
    "submitter_institution",
    "submitter_email",
    "generation_date",
)


# How do we get the 'prefix' and 'version' from the MOL Name.
# (used at the moment to handle mol_refs in Squonk-generated SD files).
# They look like this: -
#   A71EV2A-x0379_A_147_1_A71EV2A-x0379+A+147+1_LIG
#   ------------------- -
#      "Prefix"      "Version"
# And we want a 'long code' from this, e.g.: -
#   A71EV2A-x0379_A_147_v1
_re_ref_mol_long_code = re.compile(
    r"(?P<prefix>([^_]*)_(\S+)_(\d+))_(?P<version>\d+)_(.*)"
)


def dataType(a_str: str) -> str:
    """Analyse string and return postgres-compatible data type"""
    lean_str = a_str.strip()
    if not lean_str:
        return "BLANK"

    try:
        t = ast.literal_eval(lean_str)
    except (ValueError, SyntaxError):
        return "text"
    else:
        if type(t) is bool:
            return "boolean"
        if type(t) is int:
            return "integer"
        if type(t) is float:
            return "float"
        return "text"


def value_data_type(value: Any) -> str:
    """Data type of a single score value as read from the SDF"""
    # RDKit has already turned numeric-looking values into int or float
    if isinstance(value, bool):
        return "boolean"
    if isinstance(value, int):
        return "integer"
    if isinstance(value, float):
        return "float"
    return dataType(str(value))


def column_data_type(values) -> Optional[str]:
    """Data type of a whole score column, or None if it has no values"""
    types = {value_data_type(v) for v in values}
    if not types:
        return None
    if types == {"integer"}:
        return "integer"
    if types <= {"integer", "float"}:
        return "float"
    if types == {"boolean"}:
        return "boolean"
    return "text"


def _fits(stored: str, new: str) -> bool:
    """Can values of type new go into a property of type stored?"""
    if stored == "float":
        return new in ("float", "integer")
    if stored == "integer":
        return new == "integer"
    # everything else is stored as text
    return True


def _preference(new: Optional[str], result_property: ResultProperty) -> int:
    """Rank a property for values of type new, lowest first"""
    stored = result_property.data_type.data_type
    if stored == new:
        return 0
    if new is None:
        # no values, any will do
        return 1
    if stored == "float" and new == "integer":
        return 1
    if _fits(stored, new):
        # as text
        return 2
    return 3


def is_missing(value: Any) -> bool:
    """True for a score value that isn't there: blank, None or nan"""
    if isinstance(value, float):
        return math.isnan(value)
    return value is None or str(value).strip().lower() in ("", "nan", "none")


class PdbOps:
    def save_pdb_zip(
        self, pdb_file
    ) -> Tuple[Optional[Dict[str, Any]], Optional[Dict[str, str]]]:
        zfile = None
        zfile_hashvals = None
        if pdb_file:
            zf = zipfile.ZipFile(pdb_file)
            zip_lst = zf.namelist()
            zfile = {}
            zfile_hashvals = {}
            for filename in zip_lst:
                # only handle pdb files
                if filename.split(".")[-1] == "pdb":
                    # Test if Protein object already exists
                    code = filename.split("/")[-1].replace(".pdb", "")
                    test_pdb_code = filename.split("/")[-1].replace(".pdb", "")
                    test_site_obvs_objs = SiteObservation.objects.filter(
                        code=test_pdb_code
                    )

                    if len(test_site_obvs_objs) != 0:
                        # make a unique pdb code as not to overwrite existing object
                        rand_str = uuid.uuid4().hex
                        test_pdb_code = f"{code}#{rand_str}"
                        zfile_hashvals[code] = rand_str

                    fn = f"{test_pdb_code}.pdb"
                    pdb_path = default_storage.save(
                        f"tmp/{fn}", ContentFile(zf.read(filename))
                    )
                    zfile[test_pdb_code] = pdb_path

            # Close the zip file
            if zf:
                zf.close()

        return zfile, zfile_hashvals

    def run(self, params) -> Tuple[Optional[Dict[str, Any]], Optional[Dict[str, str]]]:
        return self.save_pdb_zip(params["pdb_zip"])


class MolOps:
    def __init__(
        self,
        user_id,
        sdf_filename,
        submitter_name,
        submitter_method,
        target,
        version,
        zfile,
        zfile_hashvals,
        computed_set_id,
    ):
        self.user_id = user_id
        self.sdf_filename = sdf_filename
        self.submitter_name = submitter_name
        self.submitter_method = submitter_method
        self.target_id = target
        self.version = version
        self.zfile = zfile
        self.zfile_hashvals = zfile_hashvals
        self.computed_set_id = computed_set_id

        # using the same mechanism to pass messages as validation
        self.messages: dict[str, Any] = {
            "molecule_name": [],
            "field": [],
            "warning_string": [],
        }

        self.data_type_dict = {
            k.data_type: k for k in ResultValueDataType.objects.all()
        }

        self.result_properties = {}

        # ontology design tag properties by observation pk, applied
        # once all the molecules are processed
        self.design_props: dict[int, dict[str, Any]] = {}

        # Media files are written here during task() and only moved
        # into MEDIA_ROOT once its transaction has committed
        self.staging_root: Optional[Path] = None

        # This is now the third time the target is resolved. a bit
        # stupid. fix
        try:
            target = Target.objects.get(pk=self.target_id)
        except Target.DoesNotExist as exc:
            # target's existance should be validated in the view,
            # this could hardly happen
            msg = f"Target {self.target_id} does not exist"
            logger.error(msg)
            raise IntegrityError(msg) from exc

        last_upload = target.experimentupload_set.order_by('commit_datetime').last()

        # create directory for virtual files
        self.virtual_root = (
            Path(settings.TARGET_LOADER_MEDIA_DIRECTORY)
            .joinpath(
                str(target.zip_archive),
            )
            .joinpath(
                last_upload.upload_data_dir,
            )
            .joinpath(
                'virtual_files',
            )
        )

        Path(settings.MEDIA_ROOT).joinpath(self.virtual_root).mkdir(
            parents=True, exist_ok=True
        )

    def process_pdb(self, pdb_code, zfile, zfile_hashvals) -> str | None:
        for key in zfile_hashvals.keys():
            if key == pdb_code:
                pdb_code = f"{pdb_code}#{zfile_hashvals[pdb_code]}"

        try:
            pdb_fp = zfile[pdb_code]
        except KeyError:
            return None

        # ensure filename uniqueness
        pdb_fn = "_".join([zfile[pdb_code].split("/")[-1], uuid.uuid4().hex])
        pdb_field = Path(settings.COMPUTED_SET_MEDIA_DIRECTORY).joinpath(pdb_fn)

        new_filename = self._staged_path(pdb_field)
        old_filename = Path(settings.MEDIA_ROOT).joinpath(pdb_fp)

        # there may be a case where 2 or more molfiles reference the
        # same pdb. in this case, the old pdb is already renamed to
        # new.
        if old_filename.exists() and not new_filename.exists():
            old_filename.rename(new_filename)
            os.chmod(new_filename, 0o755)

        return str(pdb_field)

    def _staged_path(self, relative) -> Path:
        """Where a media file is written until the upload commits."""
        assert self.staging_root, "media files are only written within task()"
        path = self.staging_root.joinpath(relative)
        path.parent.mkdir(parents=True, exist_ok=True)
        return path

    def _media_file(self, relative) -> Path:
        """A media file, which may be one this upload has only staged so far."""
        if self.staging_root:
            staged = self.staging_root.joinpath(relative)
            if staged.exists():
                return staged
        return Path(settings.MEDIA_ROOT).joinpath(relative)

    def _publish_staged_files(self) -> None:
        """Move the staged files into MEDIA_ROOT, at the same relative paths."""
        assert self.staging_root
        media_root = Path(settings.MEDIA_ROOT)
        for staged in sorted(self.staging_root.rglob("*")):
            if staged.is_file():
                final = media_root.joinpath(staged.relative_to(self.staging_root))
                final.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(staged, final)

        # adjust permissions for any files created
        set_directory_permissions(media_root.joinpath(self.virtual_root), 0o755)

    def _remove_zip_files(self) -> None:
        """Delete the PDBs PdbOps extracted that process_pdb did not move away."""
        for path in (self.zfile or {}).values():
            Path(settings.MEDIA_ROOT).joinpath(path).unlink(missing_ok=True)

    # use zfile object for pdb files uploaded in zip
    def get_site_observation(
        self, property_name, mol, target, compound_set, zfile, zfile_hashvals
    ) -> SiteObservation | str | None:
        # Get a SiteObservation from the molecule using
        # a named property (i.e. lhs_pdb or ref_pdb for example)

        if not mol.HasProp(property_name):
            logger.warning(
                'Molecule %s has no "%s" property (%s, %s)',
                mol,
                property_name,
                target,
                compound_set,
            )
            return None

        pdb_fn = mol.GetProp(property_name).split("/")[-1]

        if zfile:
            # pdb archive uploaded. referenced pdb file may or may not be included
            pdb_code = pdb_fn.replace(".pdb", "")
            pdb_file = self.process_pdb(
                pdb_code=pdb_code,
                zfile=zfile,
                zfile_hashvals=zfile_hashvals,
            )
            if pdb_file:
                return pdb_file
            else:
                logger.info(
                    "No protein pdb (%s) found in zipfile",
                    pdb_fn,
                )

        # pdb was not included, find the one current site observation
        # it names: exact code, then exact longcode, then a code
        # containing the name. Anything else is reported, not guessed.
        name = pdb_fn.removesuffix(".pdb")
        current = SiteObservation.objects.filter(
            experiment__experiment_upload__target__pk=target,
            superseded=False,
        )
        for lookup in ("code", "longcode", "code__contains"):
            matches = list(current.filter(**{lookup: name}).order_by("code"))
            if len(matches) == 1:
                return matches[0]
            if matches:
                codes = ", ".join(so.code for so in matches)
                msg = (
                    f'Molecule "{mol.GetProp("_Name")}": {property_name} "{name}"'
                    + f" matches more than one observation ({codes})"
                )
                logger.error(msg)
                raise IntegrityError(msg)

        msg = (
            f'Molecule "{mol.GetProp("_Name")}": {property_name} "{name}"'
            + f" matches no current observation of target {compound_set.target.title}"
            + " and is not in the uploaded PDB files"
        )
        logger.error(msg)
        raise IntegrityError(msg)

    def create_mol(self, inchi, target, name=None) -> Compound:
        # check for an existing compound, returning a Compound

        sanitized_mol = Chem.MolFromInchi(inchi, sanitize=True)
        # Stereo-preserving: enantiomers/diastereomers are distinct compounds,
        # so do NOT RemoveStereochemistry. The stored smiles/inchi/inchi_key
        # all retain stereochemistry.
        inchi = Chem.inchi.MolToInchi(sanitized_mol)
        inchi_key = Chem.InchiToInchiKey(inchi)

        # cpd_number = "1"
        qs = Compound.filter_manager.by_target(target)
        logger.debug('compounds by target: %s', qs.count())

        # duplicates possible
        cpd = qs.filter(inchi_key=inchi_key).first()
        logger.debug('cpd found: %s', cpd.pk if cpd else None)
        if not cpd:
            # no compound, create new
            # Set the Proposal (project) it applies to at creation.
            cpd = Compound(
                smiles=Chem.MolToSmiles(sanitized_mol),
                inchi=inchi,
                inchi_key=inchi_key,
                description=name,
                project=target.project,
            )
            cpd.save()
            logger.debug('cpd not found, created new: %s', cpd.pk)

        return cpd

    def set_result_properties(self, mols, score_descriptions, target) -> None:
        """Find or create one ResultProperty per score for this upload.

        The type is decided from all of the column's values, so a
        missing value or an integer among floats doesn't split the
        score into properties of different types.
        """
        mol_props = [m.GetPropsAsDict() for m in mols]
        for name, description in score_descriptions.items():
            if name in HEADER_MOL_FIELDS:
                # set_props stores the description for these
                values = [description]
            else:
                values = [props.get(name) for props in mol_props]
            data_type = column_data_type(v for v in values if not is_missing(v))

            # targets split by earlier uploads have more than one,
            # prefer the one of the same type, then one the values fit
            existing = list(
                ResultProperty.objects.filter(
                    result_property=name,
                    unit__isnull=True,
                    target=target,
                )
                .select_related("data_type")
                .order_by("pk")
            )
            existing.sort(key=partial(_preference, data_type))
            result_property = existing[0] if existing else None

            if result_property is None:
                result_property = ResultProperty.objects.create(
                    result_property=name,
                    unit=None,
                    target=target,
                    data_type=self.data_type_dict[data_type or "text"],
                )
            elif data_type and not _fits(
                result_property.data_type.data_type, data_type
            ):
                msg = (
                    f"Score '{name}' has {data_type} values, but earlier"
                    + " uploads to this target stored it as"
                    + f" {result_property.data_type.data_type}"
                )
                logger.error(msg)
                raise IntegrityError(msg)

            self.result_properties[name] = result_property

    def set_props(self, cpd, props, score_descriptions, computed_set) -> None:
        for property_name, val in score_descriptions.items():
            if property_name in HEADER_MOL_FIELDS:
                value = val
            else:
                value = props.get(property_name)

            if is_missing(value):
                continue

            if isinstance(value, float) and math.isinf(value):
                # can't be returned as JSON
                self.messages = add_warning(
                    molecule_name=cpd.virtual_molecule_name,
                    field=property_name,
                    warning_string=f"Infinite value for {property_name} ignored.",
                    validate_dict=self.messages,
                )
                continue

            result_property = self.result_properties[property_name]
            data_type = result_property.data_type.data_type

            result = Result(
                raw_value=value,
                site_observation=cpd,
                result_property=result_property,
                computed_set=computed_set,
            )

            if data_type == 'float':
                result.float_value = value
            elif data_type == 'integer':
                result.int_value = value
            else:
                result.text_value = value

            result.save()

        return None

    def set_mol(
        self, mol, target, compound_set, filename, zfile=None, zfile_hashvals=None
    ) -> SiteObservation:
        # ) -> computedmolecule:
        # Don't need...
        assert target
        assert compound_set

        smiles = Chem.MolToSmiles(mol)
        inchi = Chem.inchi.MolToInchi(mol)
        molecule_name = mol.GetProp("_Name")

        compound = self.create_mol(inchi, compound_set.target, name=molecule_name)

        insp = mol.GetProp("ref_mols")
        insp = insp.split(",")
        insp = [i.strip() for i in insp]
        logger.debug('got inspirations: %s', insp)
        insp_frags = []
        for i in insp:
            # try exact match first
            logger.debug('looking for so code %s', str(i))
            try:
                site_obvs = SiteObservation.objects.get(
                    code=str(i),
                    experiment__experiment_upload__target=compound_set.target,
                    superseded=False,
                )
                ref = site_obvs
            except SiteObservation.DoesNotExist:
                # A hack - for Squonk Job execution tests.
                # The ref_mols field doesn't contain a long or short code to simplify lookups.
                # To get to a long code we can use the defined reg-ex pattern.
                long_code = ""
                re_match = _re_ref_mol_long_code.match(i)
                if re_match:
                    prefix = re_match.group('prefix')
                    version_number = re_match.group('version')
                    # Long code is the 'prefix' and the 'version' (with a 'v')
                    long_code = f"{prefix}_v{version_number}"
                if not long_code:
                    raise IntegrityError(  # pylint: disable=raise-missing-from
                        f"Could not find long-code pattern in {i}"
                    )
                logger.warning(
                    "Search for '%s' failed - now looking for '%s' (target=%s)...",
                    i,
                    long_code,
                    compound_set.target,
                )
                try:
                    qs = SiteObservation.objects.filter(
                        longcode=long_code,
                        experiment__experiment_upload__target=compound_set.target,
                    )
                except SiteObservation.DoesNotExist:
                    raise IntegrityError(  # pylint: disable=raise-missing-from
                        f"No matching molecules found for inspiration frag {i}"
                    )

                # Why order-by here and not above?
                # And - is the response ever not 0 or 1 records?
                ref = qs.order_by("-cmpd_id").first()

            insp_frags.append(ref)

        ref_property = "ref_pdb"
        # data in ref ref_pdb field may be one of 2 things:
        # - siteobservation's short code (code field)
        # - pdb file in uploaded zipfile
        ref_so = self.get_site_observation(
            ref_property,
            mol,
            target,
            compound_set,
            zfile,
            zfile_hashvals=zfile_hashvals,
        )
        if not ref_so:
            # without one the molecule would have no protein, crystal
            # form site or conformer site
            msg = f'Molecule "{molecule_name}": no reference for {ref_property}'
            logger.error(msg)
            raise IntegrityError(msg)

        # Need a ComputedMolecule before saving.
        # Check if anything exists already...

        qs = SiteObservation.objects.filter(
            cmpd=compound,
            experiment__isnull=True,  # get only virtual observations
        ).order_by("virtual_name")
        # memo to self: ordering is fine because they all should have
        # the same number component

        if qs.exists():
            # logger.debug('found existing connected compound: %s', qs)
            # not actually latest, just last according to sorting above
            latest = qs.last()
            # regex pattern - split name like 'v1a'
            # ('(letters)(digits)(letters)' to components
            groups = re.search(r"()(\d+)(\D+)", latest.virtual_name)
            if groups is None or len(groups.groups()) != 3:
                # just a quick sanity check
                raise IntegrityError(
                    f"Non-standard virtual_name: {latest.virtual_name}"
                )
            number = groups.groups()[1]  # type: ignore [index]
            suffix = next(alphanumerator(start_from=groups.groups()[2]))  # type: ignore [index]
        else:
            # this is getting a wrong count somehow
            # count_qs = SiteObservation.objects.filter(
            #     computed_set__isnull=False,
            # ).values(
            #     'cmpd',
            # )
            # logger.debug('did not find existing connected compound: %s', count_qs.count())
            suffix = "a"
            number = (
                SiteObservation.objects.filter(
                    computed_set__isnull=False,
                )
                .values(
                    'cmpd',
                )
                .distinct()
                .count()
                + 1
            )
            # logger.debug('but number is: %s', number)

        name = f"v{str(number)}{suffix}"

        if isinstance(ref_so, SiteObservation):
            # code = ref_so.code
            pdb_info = ref_so.experiment.pdb_info
            ref_observation = ref_so
            xtalform_site = ref_so.xtalform_site
            canon_site_conf = ref_so.canon_site_conf
        else:
            # code = None
            pdb_info = ref_so
            ref_observation = None
            xtalform_site = None
            canon_site_conf = None

        # computed_molecule.site_observation_code = code
        # computed_molecule.reference_code = code
        # Extract possible reference URL and Rationale
        # URLs have to be valid URLs and rationals must contain more than one word
        ref_url: Optional[str] = (
            mol.GetProp("ref_url") if mol.HasProp("ref_url") else None
        )
        ref_url = ref_url if is_url(ref_url) else None

        rationale: Optional[str] = (
            mol.GetProp("rationale") if mol.HasProp("rationale") else None
        )
        rationale = rationale if word_count(rationale) > 1 else None

        new_so = SiteObservation(
            cmpd=compound,
            xtalform_site=xtalform_site,
            canon_site_conf=canon_site_conf,
            smiles=smiles,
            virtual_name=name,
            virtual_molecule_name=molecule_name,
            virtual_ref_url=ref_url,
            virtual_rationale=rationale,
            virtual_pdb_info=pdb_info,
            virtual_ref_observation=ref_observation,
        )
        new_so.save()

        # identifier is auto-generated, doesn't exist until saved
        filename = self.virtual_root.joinpath(
            f"{compound_set.name}_upload_{compound_set.md_ordinal}_"
            + f"{name}_{molecule_name}_{new_so.virtual_identifier}.mol"
        )

        new_so_mol = Chem.MolToMolBlock(mol)
        sdf_filename = self._staged_path(filename)
        with open(sdf_filename, "w", encoding='utf-8') as f:
            f.write(new_so_mol)

        new_so.virtual_ligand_mol = str(filename)
        new_so.save()
        assign_observation_quality_status(new_so)

        compound_set.site_observations.add(new_so)

        logger.debug('got insp_frags: %s', insp_frags)
        computed_inspirations = ComputedInspiration.objects.bulk_create(
            [
                ComputedInspiration(
                    site_observation=new_so,
                    computed_inspiration=inspiration,
                    computed_set=compound_set,
                )
                for inspiration in insp_frags
            ],
            ignore_conflicts=True,
        )

        # designs currently have no canonical site. find one through inspirations
        canon_sites = set(
            [
                k.computed_inspiration.canon_site_conf.canon_site
                for k in computed_inspirations
            ]
        )
        if len(canon_sites) == 1:
            # all inspirations from the same canon site
            canon_site = canon_sites.pop()
        else:
            # disagreement in canon site. does ref observation exitst?
            if isinstance(ref_so, SiteObservation):
                # yes, use ref
                canon_site = ref_so.canon_site_conf.canon_site
            else:
                # no, expecting canon site to be defined in the sdf
                if not mol.HasProp("canon_site"):
                    raise IntegrityError(
                        "CanonSite could not be resolved, add property"
                        + f" 'canon_site' to {molecule_name}"
                    )
                canon_site_name = mol.GetProp("canon_site").strip()
                try:
                    canon_site = CanonSite.filter_manager.by_target(
                        compound_set.target
                    ).get(name=canon_site_name, superseded=False)
                except CanonSite.DoesNotExist:
                    raise IntegrityError(  # pylint: disable=raise-missing-from
                        f"Molecule {molecule_name}: CanonSite '{canon_site_name}'"
                        + f" does not exist in target {compound_set.target.title}"
                    )

        # create pose for the new virtual observation
        p = Pose(
            canon_site=canon_site,
            compound=new_so.cmpd,
            main_site_observation=new_so,
            display_name=new_so.virtual_name,
        )

        p.save()
        new_so.pose = p
        new_so.save()

        # No update the molecule in the original file...
        add_props_to_sdf_molecule(
            sdf_file=str(sdf_filename),
            molecule=molecule_name,
            properties={"target_identifier": new_so.virtual_name},
        )

        return new_so

    def get_submission_info(self, description_mol) -> ComputedSetSubmitter:
        datestring = description_mol.GetProp("generation_date")
        try:
            date = parse(datestring, dayfirst=True)
        except ValueError as exc:
            msg = f'"{datestring}" is not a valid date'
            logger.error(msg)
            raise IntegrityError(msg) from exc

        submitter, created = ComputedSetSubmitter.objects.get_or_create(
            method=description_mol.GetProp("method"),
            email=description_mol.GetProp("submitter_email"),
        )
        if created:
            submitter.name = description_mol.GetProp("submitter_name")
            submitter.institution = description_mol.GetProp("submitter_institution")
            submitter.generation_date = date
            submitter.save()

        return submitter

    def process_mol(
        self,
        mol,
        target,
        compound_set,
        filename,
        score_descriptions,
        zfile=None,
        zfile_hashvals=None,
    ) -> int | None:
        molecule_name = mol.GetProp("_Name")
        logger.debug("+ process_mol %s", molecule_name)

        other_props = mol.GetPropsAsDict()
        skip_mol = False

        # logger.debug('other_props: %s', other_props)

        # if ref_mols or ref_pdb is missing skip the molecule
        for prop in ["ref_mols", "ref_pdb"]:
            if prop not in other_props.keys():
                self.messages = add_warning(
                    molecule_name=molecule_name,
                    field=prop,
                    warning_string=f"Property {prop} missing. Skipping molecule!",
                    validate_dict=self.messages,
                )
                skip_mol = True
            elif other_props[prop] in EMPTY_VALUES:
                self.messages = add_warning(
                    molecule_name=molecule_name,
                    field=prop,
                    warning_string=f"Property {prop} undefined. Skipping molecule!",
                    validate_dict=self.messages,
                )
                skip_mol = True

        # if any header mol fields are defined on non-header molecules
        # those values are ignored and a warning shown
        for prop in HEADER_MOL_FIELDS:
            if prop not in other_props.keys():
                # non-header molecules don't need header fields
                continue

            if other_props[prop] not in EMPTY_VALUES:
                # header fields in non-header molecules have values ignored
                self.messages = add_warning(
                    molecule_name=molecule_name,
                    field=prop,
                    warning_string=f"Property {prop} value {other_props[prop]} ignored.",
                    validate_dict=self.messages,
                )

            # get rid of the header field property on the non-header molecule
            del other_props[prop]

        if skip_mol:
            logger.warning("Skipping molecule '%s'", molecule_name)
            return None
        else:
            cpd = self.set_mol(
                mol, target, compound_set, filename, zfile, zfile_hashvals
            )
            # design tag properties are tags, not scores
            design_props = {
                k: other_props.pop(k) for k in DESIGN_TAG_FIELDS if k in other_props
            }
            if design_props:
                self.design_props[cpd.pk] = design_props
            self.set_props(cpd, other_props, score_descriptions, compound_set)

            return cpd.pk

    def set_descriptions(
        self, filename, computed_set: ComputedSet
    ) -> tuple[List[Chem.rdchem.Mol], dict[str, str]]:
        suppl = Chem.SDMolSupplier(str(filename))
        description_mol = suppl[0]

        mols = [suppl[i] for i in range(1, len(suppl))]
        descriptions_needed = list(
            {
                item
                for sublist in [list(m.GetPropsAsDict().keys()) for m in mols]
                for item in sublist
            }
        )

        computed_set.submitter = self.get_submission_info(description_mol)
        if description_mol.HasProp("ref_url"):
            computed_set.method_url = description_mol.GetProp("ref_url")
        computed_set.save()

        description_dict = description_mol.GetPropsAsDict()
        logger.debug("index mol original values: %s", description_dict)
        # score descriptions for this upload, doesn't matter if
        # created or existing
        result_descriptions = {}
        errors = []
        for key in description_dict.keys():
            if key in descriptions_needed and key not in [
                "ref_mols",
                "ref_pdb",
                "canon_site",
                "index",
                "Name",
                *DESIGN_TAG_FIELDS,
            ]:
                # NB! change made during LHS RHS unification - don't
                # create description (result property) objects here,
                # do that in set_props when saving properties. Not the
                # best solution

                value = description_dict[key]

                if key in HEADER_MOL_FIELDS:
                    if value in EMPTY_VALUES:
                        msg = f"Empty value for {key} in header molecule"
                        errors.append(msg)
                        logger.error(msg)
                    if key == "submitter_email":
                        try:
                            validate_email(value)
                        except ValidationError:
                            msg = f'"{value}" is not a valid email'
                            logger.error(msg)
                            errors.append(msg)

                result_descriptions[key] = value

        logger.debug("index mol values: %s", result_descriptions.values())
        if errors:
            raise IntegrityError(errors)

        return mols, result_descriptions

    def task(self) -> tuple[ComputedSet, dict]:
        # Truncate submitted method (lower-case)?
        # truncated_submitter_method: str = "unspecified"
        staging_parent = Path(settings.MEDIA_ROOT).joinpath("tmp")
        staging_parent.mkdir(parents=True, exist_ok=True)
        staging = TemporaryDirectory(dir=staging_parent)
        self.staging_root = Path(staging.name)
        try:
            with transaction.atomic():
                submitter_method: str = self.submitter_method
                if self.submitter_method:
                    submitter_method = self.submitter_method
                else:
                    submitter_method = "unspecified"
                    logger.warning(
                        'ComputedSet submitter method is not set. Using "%s"',
                        submitter_method,
                    )

                # Do we have any existing ComputedSets?
                try:
                    computed_set = ComputedSet.objects.get(pk=self.computed_set_id)
                    # refresh some attributes
                    computed_set.md_ordinal = F("md_ordinal") + 1
                    computed_set.upload_date = datetime.date.today()
                    computed_set.save()
                except (ValueError, ComputedSet.DoesNotExist):
                    # ValueError when pk is None
                    # no, create new

                    today: datetime.date = datetime.date.today()
                    new_ordinal: int = 1

                    try:
                        target = Target.objects.get(pk=self.target_id)
                    except Target.DoesNotExist as exc:
                        # target's existance should be validated in the view,
                        # this could hardly happen
                        msg = f"Target {self.target_id} does not exist"
                        logger.error(msg)
                        raise IntegrityError(msg) from exc

                    cs_name: str = (
                        f"{submitter_method}-{str(today)}-"
                        + f"{get_column_letter(new_ordinal)}"
                    )

                    # now that I have a name, I can check whether this
                    # target already has this set
                    try:
                        # this feels wrong, I think it's better if the
                        # object is resolved in the view.. or maybe in
                        # validate task..
                        computed_set = ComputedSet.objects.get(
                            name=cs_name,
                            target=target,
                        )
                    except ComputedSet.DoesNotExist:
                        # and only now create new set
                        logger.info('Creating new ComputedSet "%s"', cs_name)

                        computed_set = ComputedSet(
                            name=cs_name,
                            md_ordinal=new_ordinal,
                            upload_date=today,
                            # method=self.submitter_method[: ComputedSet.LENGTH_METHOD],
                            method=self.submitter_method,
                            target=target,
                            spec_version=float(self.version.strip('ver_')),
                        )

                    if self.user_id:
                        try:
                            computed_set.owner_user = User.objects.get(id=self.user_id)
                        except User.DoesNotExist as exc:
                            msg = f"User {self.user_id} does not exist"
                            logger.error(msg)
                            raise IntegrityError(msg) from exc

                    else:
                        # The User ID may only be None if AUTHENTICATE_UPLOAD is False.
                        # Here the ComputedSet owner will take on a default (anonymous) value.
                        assert settings.AUTHENTICATE_UPLOAD is False

                    computed_set.save()

                # Set descriptions in return for the Molecules.
                # This also sets the submitter and method URL properties of the computed set
                # while also saving it.
                sdf_filename = str(self.sdf_filename)
                mols_to_process, score_descriptions = self.set_descriptions(
                    filename=sdf_filename, computed_set=computed_set
                )
                self.set_result_properties(
                    mols_to_process, score_descriptions, computed_set.target
                )

                # Process the molecules
                logger.info("%s mols_to_process=%s", computed_set, len(mols_to_process))
                so_ids = []
                for i in range(len(mols_to_process)):
                    logger.debug(
                        "processing mol %s: %s", i, mols_to_process[i].GetProp("_Name")
                    )
                    so_pk = self.process_mol(
                        mols_to_process[i],
                        self.target_id,
                        computed_set,
                        sdf_filename,
                        score_descriptions,
                        self.zfile,
                        self.zfile_hashvals,
                    )
                    so_ids.append(so_pk)

                tagger = TagManager(computed_set.target)
                so_qs = SiteObservation.objects.filter(pk__in=so_ids)
                for msg in tagger.tag_new_designs(so_qs, self.design_props):
                    self.messages = add_warning(
                        molecule_name="",
                        field="design tags",
                        warning_string=msg,
                        validate_dict=self.messages,
                    )

            # committed, so the files can go into place
            self._publish_staged_files()

        except IntegrityError as exc:
            raise ValueError(exc.args[0]) from exc

        finally:
            # whatever went wrong, nothing written is left behind
            staging.cleanup()
            self.staging_root = None
            self._remove_zip_files()

        # assuming no errors, write the files

        # check compound set folder exists.
        cmp_set_folder = os.path.join(
            settings.MEDIA_ROOT, settings.COMPUTED_SET_MEDIA_DIRECTORY
        )
        if not os.path.isdir(cmp_set_folder):
            logger.info("Making ComputedSet folder (%s)", cmp_set_folder)
            os.mkdir(cmp_set_folder)

        # move and save the compound set
        new_filename = (
            Path(settings.MEDIA_ROOT)
            .joinpath(settings.COMPUTED_SET_MEDIA_DIRECTORY)
            .joinpath(
                f"{computed_set.name}_upload_{computed_set.md_ordinal}_{Path(sdf_filename).name}"
            )
        )
        os.rename(sdf_filename, new_filename)
        computed_set.submitted_sdf = Path(sdf_filename).name
        computed_set.written_sdf_filename = new_filename
        computed_set.save()

        logger.info("Created %s", computed_set)

        return computed_set, self.messages


def blank_mol_vals(sdf_file) -> Tuple[str, str, str]:
    """Returns the submitter name, method and version (_Name) if present.
    If not present the corresponding values are empty strings.
    """
    suppl = Chem.SDMolSupplier(sdf_file)
    if not suppl:
        return "", "", ""
    # print('%d mols detected (including blank mol)' % (len(suppl),))
    blank_mol = suppl[0]
    if not blank_mol:
        return "", "", ""

    # Get submitter name/info for passing into upload to get unique name
    submitter_name = ""
    if blank_mol.HasProp("submitter_name"):
        submitter_name = blank_mol.GetProp("submitter_name")

    submitter_method = ""
    if blank_mol.HasProp("method"):
        submitter_method = blank_mol.GetProp("method")

    version = ""
    if blank_mol.HasProp("_Name"):
        version = blank_mol.GetProp("_Name")

    return submitter_name, submitter_method, version
