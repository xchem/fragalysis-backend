import copy
import hashlib
import logging
import re
from typing import Any, Generator

import numpy as np
import pandas as pd
from django.conf import settings
from django.contrib.auth.models import User
from django.core.cache import caches
from django.core.exceptions import MultipleObjectsReturned
from django.db import IntegrityError, transaction
from django.db.models import (
    CharField,
    Count,
    Exists,
    F,
    OuterRef,
    Q,
    QuerySet,
    Subquery,
    Value,
)
from django.db.models.functions import Concat

from scoring.models import SiteObservationGroup

from .models import (
    CanonSite,
    CanonSiteConf,
    Compound,
    CompoundIdentifier,
    CompoundIdentifierType,
    Pose,
    QualityStatusType,
    QuatAssembly,
    SiteObservation,
    SiteObservationQualityStatus,
    SiteObservationTag,
    SiteObvsSiteObservationTag,
    TagCategory,
    TagTemplate,
    Target,
    Xtalform,
    XtalformQuatAssembly,
    XtalformSite,
)
from .utils import alphanumerator, clean_object_id

logger = logging.getLogger(__name__)

# Categories of the tags the target loader generates from XChemAlign
# output, they aren't curated in metadata.csv
TAG_CATEGORIES = (
    'ConformerSites',
    'CanonSites',
    'CrystalformSites',
    'Quatassemblies',
    'Crystalforms',
)

# The 'All' tag of each side, in a category of its own. Every
# observation gets it automatically (TagManager.tag_all), so it's not
# in metadata.csv
ALL_CATEGORIES = ('All data', 'All designs')

# Categories users don't apply templates from: the automatic ones (XCA,
# 'All', and 'Other' for the upload tag) and the legacy ones nobody adds
# to any more. Site and User defined tags are created, not applied
CLOSED_CATEGORIES = (*TAG_CATEGORIES, *ALL_CATEGORIES, 'Other', 'Series', 'Forum')


def side(is_hit: bool) -> str:
    """Side of a category (TagCategory.is_hit) in messages."""
    return 'hit' if is_hit else 'design'


# Design tags assigned automatically at computed set upload: SDF
# property -> (tag category, {value in property: tag name})
DESIGN_TAG_RULES: dict[str, tuple[str, dict[str, str]]] = {
    'compound_tags': (
        'Compound',
        {
            'building block': 'Building block',
            'product': 'Product',
            'catalogue': 'Catalogue',
        },
    ),
    'pose_tags': (
        'Pose',
        {
            'scaffold': 'Scaffold',
            'elaboration': 'Elaboration',
            'cycle01': 'Cycle01',
            'cycle02': 'Cycle02',
            'cycle03': 'Cycle03',
            'cycle04': 'Cycle04',
            'cycle05': 'Cycle05',
        },
    ),
    'enumeration_method': (
        'Enumeration Method',
        {
            'fragmenstein': 'Fragmenstein',
            'knitwork_pure': 'Knitwork pure',
            'knitwork_impure': 'Knitwork impure',
            'terass': 'TERASS',
            'syndirella': 'Syndirella',
        },
    ),
    'pose_method': (
        'Pose Method',
        {
            'fragmenstein': 'Fragmenstein',
            'terass': 'TERASS',
            'mocassin': 'MoCASSIn',
            'gnina': 'GNINA',
        },
    ),
}
DESIGN_TAG_FIELDS = tuple(DESIGN_TAG_RULES.keys())

META_HEADER = {
    'Code': 'code',
    'Long code': 'longcode',
    'Experiment code': 'experiment__code',
    'Compound code': 'cmpd__compound_code',
    'Smiles': 'smiles',
    'Centroid res': 'canon_site_conf__canon_site__centroid_res',
    'Downloaded': 'downloaded',
}

POSE_COL = {'Pose': 'pose__display_name'}


class TagSubquery(Subquery):
    """Annotate SiteObservation with tag of given category"""

    def __init__(self, category):
        # fmt: off
        query = SiteObservationTag.objects.filter(
            pk=Subquery(
                SiteObvsSiteObservationTag.objects.filter(
                    site_observation=OuterRef(OuterRef('pk')),
                    site_obvs_tag__template__category__category=category,
                ).values('site_obvs_tag')[:1]
            )
        ).annotate(
            combitag=Concat(
                F('tag_prefix'),
                Value(' - '),
                F('tag'),
                output_field=CharField(),
            ),
        ).values('combitag')[0:1]
        super().__init__(query)
        # fmt: on


class UploadTagSubquery(Subquery):
    """Annotate SiteObservation with tag of given category"""

    def __init__(self, category):
        # fmt: off
        query = SiteObservationTag.objects.filter(
            pk=Subquery(
                SiteObvsSiteObservationTag.objects.filter(
                    site_observation=OuterRef(OuterRef('pk')),
                    site_obvs_tag__template__category__category=category,
                ).values('site_obvs_tag')[:1]
            )
        ).values('upload_name')[0:1]
        super().__init__(query)
        # fmt: on


class ShortTagSubquery(Subquery):
    """Annotate SiteObservation with short tag of given category"""

    def __init__(self, category):
        # fmt: off
        query = SiteObservationTag.objects.filter(
            pk=Subquery(
                SiteObvsSiteObservationTag.objects.filter(
                    site_observation=OuterRef(OuterRef('pk')),
                    site_obvs_tag__template__category__category=category,
                ).values('site_obvs_tag')[:1]
            )
        ).values('short_tag')[0:1]
        super().__init__(query)
        # fmt: on


class CuratedTagSubquery(Exists):
    """Annotate SiteObservation with tag of given category"""

    def __init__(self, tag):
        query = SiteObvsSiteObservationTag.objects.filter(
            site_observation=OuterRef('pk'),
            site_obvs_tag=tag,
        )
        super().__init__(query)


class CustomIdentifierSubquery(Subquery):
    """Annotate SiteObservation with short tag of given category"""

    def __init__(self, identifier_type):
        # fmt: off
        query = CompoundIdentifier.objects.filter(
            type__name=identifier_type,
            compound=OuterRef('cmpd'),
        ).values('name')[0:1]
        super().__init__(query)
        # fmt: on


def get_tag_cols(columns):
    # curated tag columns are labelled '[category] tag name', XCA and
    # 'All' tags aren't curated
    return [
        k
        for k in columns
        if k.startswith('[')
        and ']' in k
        and not any(
            k.startswith(f'[{cat}]') for cat in (*TAG_CATEGORIES, *ALL_CATEGORIES)
        )
    ]


def tag_column_label(so_tag: SiteObservationTag) -> str:
    """metadata.csv column label for a curated tag, '[Data type] Fragment
    screen'. Copies of Site and User defined tags share the name, they
    go by their upload_name, '[Site] Pocket (2)'.
    """
    name = so_tag.upload_name if so_tag.template.extendable else so_tag.tag
    return f'[{so_tag.tag_category.category}] {name}'


def resolve_tag_column(label: str) -> tuple[TagCategory | None, str, str | None]:
    """Parse a metadata.csv tag column label.

    Returns (category, tag name, error message). Category is None when
    it couldn't be resolved.
    """
    category_label, tagname = strip_catname(label)
    if not category_label:
        return None, tagname, f'Category name not given for tag {label}'

    try:
        return TagCategory.objects.get(category=category_label), tagname, None
    except TagCategory.DoesNotExist:
        return None, tagname, f"Unknown category name '{category_label}'"


def strip_alias(alias: str) -> str:
    """Strip prefix from alias if present"""
    splits = alias.split('-')
    if len(splits) == 1:
        return alias
    else:
        return splits[1].strip()


def strip_catname(tag: str) -> tuple[str | None, str]:
    # tag names (tc) are coming in format like '[Other] P2 Wave 1'
    # where [Other] is category. extract the name and category
    splits = tag.split(']')
    category_name = None
    if len(splits) > 0:
        category_name = splits[0].strip('[ ')
        # if for some reason user decided to use brackets in tagname
        tagname = ']'.join(splits[1:]).strip()

    return category_name, tagname


def validate_aliases(df) -> tuple[list[tuple[str, str, str]], list[str]]:
    """Check upload name and alias combinations.

    Each upload name should have only one alias and vice versa. Returns
    (category, upload name, alias) triples, upload names are only
    unique within a category.
    """
    result = []
    errors = []
    for cat in TAG_CATEGORIES:
        col_upload = f'{cat} upload name'
        col_alias = f'{cat} alias'

        tag_groups = df.loc[:, [col_upload, col_alias]].groupby(col_upload).groups
        for tag in tag_groups.keys():
            name_groups = (
                df.loc[tag_groups[tag], [col_upload, col_alias]]
                .groupby([col_upload, col_alias])
                .groups
            )
            if len(name_groups) == 1:
                # key in this name_groups is tuple(upload_name, alias)
                result.append((cat, *next(iter(name_groups.keys()))))
            else:
                # this means multiple groups, multiple aliases for the same tag
                msg = f"Inconsistent aliases for tag '{tag}': " + ':'.join(
                    [
                        f"'{key[1]}' in rows {list(row_idx)}"
                        for key, row_idx in name_groups.items()
                    ]
                )

                logger.warning(msg)
                errors.append(msg)
    return result, errors


def get_metadata_fields(target: Target) -> tuple[list[str], dict[str, Any], list[str]]:
    """Compile metadata.csv header and annotation objects."""

    annotations = {}

    header: list[str] = list(META_HEADER.keys())
    values: list[str] = list(META_HEADER.values())

    # add auto-generated names first...
    for category in TagCategory.objects.filter(category__in=TAG_CATEGORIES):
        upload_tag = get_ann_tag(f'{category.category} upload name')
        values.append(upload_tag)
        header.append(f'{category.category} upload name')
        annotations[upload_tag] = UploadTagSubquery(category.category)

    # ... then the short tags, ...
    for category in TagCategory.objects.filter(category__in=TAG_CATEGORIES):
        short_tag = get_ann_tag(f'{category.category} short tag')
        values.append(short_tag)
        header.append(f'{category.category} short tag')
        annotations[short_tag] = ShortTagSubquery(category.category)

    # ... then aliases, ...
    for category in TagCategory.objects.filter(category__in=TAG_CATEGORIES):
        tag = get_ann_tag(f'{category.category} alias')
        values.append(tag)
        header.append(f'{category.category} alias')
        annotations[tag] = TagSubquery(category.category)

    values.append(next(iter(POSE_COL.values())))
    header.append(next(iter(POSE_COL.keys())))

    # ... then the curated tags: the target's tags, and an empty column
    # for every ontology tag the target doesn't have yet, so it can be
    # ticked in the file (sync_curated_tags creates it then) ...
    tag_columns = [
        (so_tag, CuratedTagSubquery(so_tag)) for so_tag in curated_tags(target)
    ]
    unused = (
        TagTemplate.objects.filter(extendable=False)
        .exclude(category__category__in=CLOSED_CATEGORIES)
        .exclude(siteobservationtag__target=target)
        .select_related('category')
    )
    tag_columns.extend(
        (new_template_tag(target, template), Value(False)) for template in unused
    )
    tag_columns.sort(
        key=lambda column: (
            not column[0].tag_category.is_hit,
            column[0].tag_category.category,
            tag_column_label(column[0]),
        )
    )
    for so_tag, annotation in tag_columns:
        label = tag_column_label(so_tag)
        tagname = get_ann_tag(label)
        values.append(tagname)
        header.append(label)
        annotations[tagname] = annotation

    # fmt: off

    # and finally custom identifiers
    custom_identifiers = CompoundIdentifierType.objects.filter(
        name__in=CompoundIdentifier.objects.filter(
            # NB! see comment about filter_manager in managers.py for
            # compound only fetching LHS upload compounds. not
            # convinced it's the desired behaviour here
            compound__in=Compound.filter_manager.by_target(target=target),
        ).values('type'),
    ).values_list('name', flat=True)
    header.extend(custom_identifiers)
    for identifier in custom_identifiers:
        ann_name = get_ann_tag(identifier)
        values.append(ann_name)
        annotations[ann_name] = CustomIdentifierSubquery(identifier)

    # and finally-finally quality states
    header.extend([
        'Main status',
        'GOOD count',
        'MEDIOCRE count',
        'BAD count',
    ])
    values.extend([
        'main_status',
        'count_good',
        'count_mediocre',
        'count_bad',
    ])
    annotations['main_status'] = Subquery(
        SiteObservationQualityStatus.objects.filter(
            site_observation=OuterRef('pk'),
            main_status=True,
        ).values('status')
    )
    annotations['count_good'] = Count(
        'siteobservationqualitystatus',
        filter=Q(siteobservationqualitystatus__status__status='GOOD'),
    )
    annotations['count_mediocre'] = Count(
        'siteobservationqualitystatus',
        filter=Q(siteobservationqualitystatus__status__status='MEDIOCRE'),
    )
    annotations['count_bad'] = Count(
        'siteobservationqualitystatus',
        filter=Q(siteobservationqualitystatus__status__status='BAD'),
    )

    # and finally-finally-finally refinementresolution from soakdb
    header.append('RefinementResolution')
    values.append('refinementresolution')
    annotations['refinementresolution'] = F('experiment__refinement_resolution')
    # annotations['refinementresolution'] = Subquery(
    #     SiteObservation.objects.filter(
    #         pk=OuterRef('pk'),
    #     ).values('experiment__refinement_resolution')
    # )

    return header, annotations, values


def load_tags_from_file(filename: str, target: Target, user: User | None = None) -> list[str]:  # type: ignore [return]
    # from viewer.tags import load_tags_from_file; from viewer.models import Target; target = Target.objects.get(pk=1); load_tags_from_file('metadata.csv', target)

    errors: list[str] = []

    try:
        df = pd.read_csv(filename)
    except pd.errors.EmptyDataError:
        msg = f'{filename} is empty'
        errors.append(msg)
        logger.error(msg)
        return errors
    except pd.errors.ParserError as exc:
        # a malformed CSV is the user's file, not a server error. The
        # usual case is a row longer than the header
        logger.error('%s could not be parsed: %s', filename, exc)
        fields = re.search(r'Expected (\d+) fields in line (\d+), saw (\d+)', str(exc))
        if fields:
            header, line, row = fields.groups()
            msg = (
                f'{filename}: line {line} has {row} columns but the header has'
                + f' {header}. Check the file is a metadata.csv from a current'
                + ' download, and that no values were split into extra columns'
            )
        else:
            msg = f'{filename} is not a valid CSV file'
        errors.append(msg)
        return errors
    except UnicodeDecodeError:
        try:
            df = pd.read_excel(filename)
        except ValueError:
            msg = f'{filename} is not a valid CSV or XLSX file'
            errors.append(msg)
            logger.error(msg)
            return errors

    tag_cols = get_tag_cols(df.columns)

    logger.debug('tag_cols :%s', tag_cols)

    # a quick sanity check for file cols
    header, _, _ = get_metadata_fields(target)
    unknowns = [k for k in df.columns if k not in header and k not in tag_cols]
    if unknowns:
        for c in unknowns:
            msg = f"Invalid column name: '{c}'"
            logger.warning(msg)
            errors.append(msg)

    for column in tag_cols:
        df[column] = df[column].fillna(False)
        df[column], errors = sanitize_boolean_column(df[column], errors)

    tag_aliases, alias_errors = validate_aliases(df)
    errors.extend(alias_errors)

    try:
        with transaction.atomic():
            tags = SiteObservationTag.objects.filter(
                template__category__category__in=TAG_CATEGORIES,
                target=target,
            )

            # fmt: off
            qs = SiteObservation.filter_manager.by_target(
                target=target,
            ).filter(
                longcode__in=df['Long code'],
            )
            # fmt: on

            alias_update = []
            for category, upload_name, alias in tag_aliases:
                try:
                    tag = tags.get(
                        template__category__category=category,
                        upload_name=upload_name,
                    )
                except SiteObservationTag.DoesNotExist:
                    msg = f"Unknown tag '{upload_name}'"
                    logger.error(msg)
                    errors.append(msg)
                    continue

                tagname = strip_alias(alias)

                if tag.tag != tagname:
                    tag.tag = tagname
                    alias_update.append(tag)

            logger.debug('alias updates %s', alias_update)
            SiteObservationTag.objects.bulk_update(alias_update, ['tag'])
            # bulk_update bypasses post_save signals, so clear page cache here.
            caches[settings.CACHE_MIDDLEWARE_ALIAS].clear()

            poses = Pose.objects.filter(
                main_site_observation__experiment__experiment_upload__target=target,
            )

            # the spreadsheet is considered to be the new truth, make
            # the db match. procedure:
            # - delete poses that should be deleted
            # - create a new ones
            # - attach orphaned observations to poses

            # NB! display name column is not guaranteed to be unique,
            # but I have nothing else to go on from the file
            pose_current = set(poses.values_list('display_name', flat=True))
            pose_df = set(df[next(iter(POSE_COL.keys()))])

            pose_delete = pose_current.difference(pose_df)
            pose_create = pose_df.difference(pose_current)

            poses.filter(display_name__in=pose_delete).delete()
            for pose_name in pose_create:
                logger.debug('fetching pose name %s', pose_name)
                so_df = df.loc[
                    df[next(iter(POSE_COL.keys()))] == pose_name, 'Long code'
                ]
                logger.debug('so_df %s', so_df)
                so_qs = qs.filter(longcode__in=so_df)
                logger.debug('pose so queryset: %s', so_qs)

                if not so_qs.exists():
                    msg = (
                        f'No observations found for pose {pose_name}.'
                        + ' Most likely upload data is incompatible with target data.'
                    )
                    logger.error(msg)
                    errors.append(msg)
                    continue

                try:
                    main_so = so_qs.get(code=pose_name)
                except SiteObservation.DoesNotExist:
                    # if the user is using custom pose name and it's
                    # not traceable back to observation
                    main_so = so_qs.first()
                    logger.debug('first main_so: %s', main_so)

                pose = Pose(
                    canon_site=main_so.canon_site_conf.canon_site,
                    compound=main_so.cmpd,
                    main_site_observation=main_so,
                    display_name=pose_name,
                )
                logger.debug('so pose instance: %s', pose)
                pose.save()

                # attach rest of the observations
                for so in so_qs:
                    so.pose = pose
                    logger.debug('so instance: %s', so)
                    so.save()

            # refresh the poses and...
            poses = Pose.objects.filter(
                main_site_observation__experiment__experiment_upload__target=target,
            )

            # ...check if there's any observations that do not belong to correct pose
            so_update = []
            for so in qs:
                pose_name = df.loc[
                    df['Long code'] == so.longcode, next(iter(POSE_COL.keys()))
                ].to_numpy()[0]
                if so.pose is None or so.pose.display_name != pose_name:
                    try:
                        pose = poses.get(display_name=pose_name)
                    except Pose.DoesNotExist as exc:
                        msg = f'This should not have happened: {exc}'
                        logger.error(msg)
                        errors.append(msg)
                        continue
                    except MultipleObjectsReturned as exc:
                        msg = f'This should not have happened: {exc}'
                        logger.error(msg)
                        errors.append(msg)
                        continue

                    # either of these error conditions should happen, the
                    # first is taken care by creating all the missing sets
                    # above, and the other with the set operation that
                    # discards the duplicates. leavnig it in just in case
                    # something goes horribly wrong

                    # concrete pose found, continue
                    so.pose = pose
                    so_update.append(so)

            logger.debug('so bulk update %s', so_update)
            SiteObservation.objects.bulk_update(so_update, ['pose'])
            # bulk_update bypasses post_save signals, so clear page cache here.
            caches[settings.CACHE_MIDDLEWARE_ALIAS].clear()

            errors.extend(sync_curated_tags(df, tag_cols, qs, target, user))

            # tags done, read quality as well
            qual_column = 'Main status'
            qual_states = []
            for status_type in QualityStatusType.objects.exclude(status='NONE'):
                codes = df.loc[df[qual_column] == status_type.status][
                    'Long code'
                ].unique()
                for code in codes:
                    try:
                        so = qs.get(longcode=code)
                    except SiteObservation.DoesNotExist:
                        msg = (
                            f'SiteObservation {code} does not exist for {target.title}'
                        )
                        logger.error(msg)
                        errors.append(msg)
                        continue

                    # only add status if current main exists and is
                    # something else
                    add_status = False
                    try:
                        main_status = so.siteobservationqualitystatus_set.get(
                            main_status=True
                        )
                        if main_status.status == status_type:
                            add_status = True
                    except SiteObservationQualityStatus.DoesNotExist:
                        add_status = True

                    # there's a constraint in the model, so I don't
                    # think multiple objects needs to be handled here

                    if add_status:
                        qual_states.append(
                            SiteObservationQualityStatus(
                                site_observation=so,
                                status=status_type,
                                user=user,
                                main_status=True,
                                comment='Loaded from metadata.csv',
                            )
                        )

            SiteObservationQualityStatus.objects.bulk_create(qual_states)

            if errors:
                # log all errors
                logger.info('Errors found processing metadata file:')
                for line in errors:
                    logger.info('err: %s', line)
                raise IntegrityError('Errors encountered when processing metadata file')

    except IntegrityError:
        # TODO: need to give user feedback what went wrong but
        # don't know which mechanim is going to be used
        return errors


def sanitize_boolean_column(column, errors):
    """
    Sanitize a DataFrame column to boolean values.
    Handles various representations of booleans such as:
    - Python booleans
    - String representations ('True', 'False', 'true', 'false', 'yes', 'no')
    - Numeric representations (1, 0)
    """
    # don't understans why it considers int and str numbers to be the same
    true_values = {  # pylint: disable=duplicate-value
        'true',
        '1',
        't',
        'y',
        'yes',
        'True',
        'TRUE',
        True,
        1,
    }
    false_values = {  # pylint: disable=duplicate-value
        'false',
        '0',
        'f',
        'n',
        'no',
        'False',
        'FALSE',
        False,
        0,
        None,
        '',
        np.nan,
    }

    def convert_to_boolean(value, column, errors):
        if value in true_values:
            return True
        elif value in false_values:
            return False
        else:
            errors.append(f"Invalid boolean value '{value}' in column '{column}'")
            return value

    return column.apply(convert_to_boolean, args=(column.name, errors)), errors


def get_ann_tag(input_str: str) -> str:
    return hashlib.md5(input_str.encode()).hexdigest()


def parse_design_tag_value(value: Any) -> list[str]:
    """Normalise a design tag property to a list of lower case values.

    SDF properties are strings, lists are expected comma separated
    ('scaffold, cycle01'). Brackets and quotes ("['scaffold']") are
    tolerated.
    """
    if value is None:
        return []
    items = value if isinstance(value, (list, tuple)) else str(value).split(',')
    result = []
    for item in items:
        item = str(item).strip().strip('[]').strip().strip('\'"').strip().lower()
        if item:
            result.append(item)
    return result


def match_design_tags(props: dict[str, Any]) -> tuple[list[tuple[str, str]], list[str]]:
    """Match design tag properties against DESIGN_TAG_RULES.

    Returns the (category, tag name) pairs to assign and messages about
    unrecognised values.
    """
    tags = []
    unknown = []
    for field, value in props.items():
        try:
            category, rules = DESIGN_TAG_RULES[field]
        except KeyError:
            continue
        for item in parse_design_tag_value(value):
            try:
                tags.append((category, rules[item]))
            except KeyError:
                unknown.append(f"Unknown value '{item}' in {field}, not tagged")
    return tags, unknown


def is_hit_observation(site_observation: SiteObservation) -> bool:
    """Experimental observations are hits, computed ones designs."""
    return site_observation.experiment_id is not None  # type: ignore[attr-defined]


def check_observation_groups(
    so_tag: SiteObservationTag, site_observations
) -> list[str]:
    """Hit tags can only go on hits and design tags on designs.

    Returns a list of error messages, empty if all is fine.
    """
    category = so_tag.tag_category
    return [
        f"Tag '{so_tag.tag}' ({side(category.is_hit)} tag) cannot be applied to"
        + f" {side(is_hit_observation(so))} observation"
        + f" '{so.longcode or so.virtual_name}'"
        for so in site_observations
        if is_hit_observation(so) != category.is_hit
    ]


def is_appliable(template: TagTemplate) -> bool:
    """Users apply the ontology templates to observations, the tag is
    made from the template.
    """
    return (
        not template.extendable and template.category.category not in CLOSED_CATEGORIES
    )


def new_template_tag(target: Target, template: TagTemplate) -> SiteObservationTag:
    """Unsaved tag made from an ontology template, the template's
    fields are copied.
    """
    return SiteObservationTag(
        target=target,
        template=template,
        tag=template.name,
        upload_name=template.name,
        short_tag=template.name,
        tag_prefix='',
        help_text=template.description,
        colour=template.colour,
        discourse_url=template.discourse_url,
    )


def template_tag(target: Target, template: TagTemplate) -> SiteObservationTag:
    """The target's tag made from an ontology template, created on first
    use. Named after the template, so there's one per target.
    """
    try:
        return SiteObservationTag.objects.get(
            target=target, template=template, upload_name=template.name
        )
    except SiteObservationTag.DoesNotExist:
        so_tag = new_template_tag(target, template)
        so_tag.save()
        return so_tag


def get_template_tag(target: Target, category: str, name: str) -> SiteObservationTag:
    template = TagTemplate.objects.get(category__category=category, name=name)
    return template_tag(target, template)


def curated_tags(target: Target) -> QuerySet[SiteObservationTag]:
    """Tags written to and read from metadata.csv: everything except
    the automatic XCA and 'All' tags.
    """
    return (
        SiteObservationTag.objects.filter(target=target)
        .exclude(template__category__category__in=(*TAG_CATEGORIES, *ALL_CATEGORIES))
        .select_related('template__category')
        .order_by(
            '-template__category__is_hit',
            'template__category__category',
            'tag',
            'upload_name',
        )
    )


def extendable_template(category: TagCategory) -> TagTemplate | None:
    """The template users create tags from in the category, None if they
    can't (anything but Site and User defined).
    """
    return TagTemplate.objects.filter(category=category, extendable=True).first()


# Fields an extendable tag passes on to its copies
COPIED_FIELDS = (
    'tag',
    'short_tag',
    'tag_prefix',
    'colour',
    'discourse_url',
    'help_text',
    'additional_info',
    'hidden',
    'site_definition',
)


def free_upload_name(target: Target, template: TagTemplate, name: str) -> str:
    """The name, or the first free 'name (2)', 'name (3)'... among the
    target's tags from the template.
    """
    taken = set(
        SiteObservationTag.objects.filter(
            target=target,
            template=template,
            upload_name__startswith=name,
        ).values_list('upload_name', flat=True)
    )
    candidate, n = name, 1
    while candidate in taken:
        n += 1
        candidate = f'{name} ({n})'
    return candidate


def copy_tag(so_tag: SiteObservationTag, user: User | None) -> SiteObservationTag:
    """Unsaved copy of an extendable (Site, User defined) tag, to be
    applied to a new set of observations.

    The copy shares the template and the name, upload_name keeps it
    apart. Observations are not copied.
    """
    assert so_tag.template.extendable, f'{so_tag!r} is not extendable'
    return SiteObservationTag(
        template=so_tag.template,
        target=so_tag.target,
        user=user,
        upload_name=free_upload_name(so_tag.target, so_tag.template, so_tag.tag),
        **{field: copy.deepcopy(getattr(so_tag, field)) for field in COPIED_FIELDS},
    )


def restore_site_tag(
    target: Target, template: TagTemplate, upload_name: str, user: User | None
) -> SiteObservationTag:
    """Recreate a Site tag missing from the target, as a copy of a Site
    tag of the same name (the original or one of its copies, they share
    the name and the definition).

    Returns the saved tag. Raises ValueError when there's no such tag or
    the same named ones are defined differently.
    """
    # a copy goes by 'Pocket (2)', its name is 'Pocket'
    name = re.sub(r' \(\d+\)$', '', upload_name)
    sources = SiteObservationTag.objects.filter(target=target, template=template)
    sources = sources.filter(tag=upload_name) or sources.filter(tag=name)
    if not sources:
        raise ValueError(
            f"Unknown tag '[Site] {upload_name}', a Site tag can only be"
            + " restored from metadata as a copy of one with the same name"
        )
    source = sources[0]
    if any(k.site_definition != source.site_definition for k in sources):
        raise ValueError(
            f"Site tags named '{source.tag}' have different site definitions,"
            + f" can't tell which one '[Site] {upload_name}' was"
        )
    so_tag = copy_tag(source, user)
    so_tag.upload_name = upload_name
    so_tag.save()
    return so_tag


def sync_curated_tags(df, tag_cols, qs, target, user) -> list[str]:
    """Make the target's curated tags match the metadata.csv file.

    A ticked ontology tag the target doesn't have yet is created from
    its template. User defined tags are created if missing and deleted
    if missing from the file. A missing Site tag is restored as a copy
    of one with the same name (restore_site_tag), any other unknown tag
    is an error. Tag membership is synced for the observations present in the file
    only.
    """
    errors: list[str] = []

    seen = set()
    for column in tag_cols:
        category, tagname, error = resolve_tag_column(column)
        if error:
            logger.error(error)
            errors.append(error)
            continue
        assert category

        # as in tag_column_label: extendable tags go by upload_name, the
        # rest by their name
        so_tags = SiteObservationTag.objects.filter(
            Q(template__extendable=True, upload_name=tagname)
            | Q(template__extendable=False, tag=tagname),
            target=target,
            template__category=category,
        )

        tagged = qs.filter(longcode__in=df.loc[df[column] == True]['Long code'])
        untagged = qs.filter(longcode__in=df.loc[df[column] == False]['Long code'])

        try:
            so_tag = so_tags.get()
        except SiteObservationTag.DoesNotExist:
            ontology = TagTemplate.objects.filter(
                category=category, name=tagname
            ).first()
            # User defined tags are created by name alone, Site tags
            # need a definition, taken from one with the same name
            template = extendable_template(category)
            if ontology is not None and is_appliable(ontology):
                if not tagged.exists():
                    # not applied, no need for the target's tag
                    continue
                so_tag = template_tag(target, ontology)
            elif template is not None and template.is_site:
                try:
                    so_tag = restore_site_tag(target, template, tagname, user)
                except ValueError as exc:
                    logger.error(exc)
                    errors.append(str(exc))
                    continue
            elif template is None:
                msg = f"Unknown tag '{column}', it cannot be created from metadata"
                logger.error(msg)
                errors.append(msg)
                continue
            else:
                so_group = SiteObservationGroup(target=target)
                so_group.save()
                so_tag = SiteObservationTag(
                    tag=tagname,
                    tag_prefix='',
                    upload_name=tagname,
                    template=template,
                    target=target,
                    user=user,
                    mol_group=so_group,
                    short_tag=tagname,
                )
                logger.debug('so tag instance: %s', so_tag)
                so_tag.save()

        seen.add(so_tag.pk)

        group_errors = check_observation_groups(so_tag, tagged)
        if group_errors:
            errors.extend(group_errors)
            continue

        so_tag.site_observations.add(*tagged)
        so_tag.site_observations.remove(*untagged)
        if so_tag.mol_group:
            so_tag.mol_group.site_observation.add(*tagged)
            so_tag.mol_group.site_observation.remove(*untagged)

    # user tags missing from the file are deleted
    for so_tag in curated_tags(target).exclude(pk__in=seen):
        if so_tag.template.extendable and not so_tag.is_site:
            logger.debug('deleting tag %s', so_tag)
            so_tag.delete()

    return errors


class TagManager:
    def __init__(self, target):
        self.target = target

    def add_tags_to_canon_sites(self, qs: QuerySet[CanonSite]):
        cat = TagCategory.objects.get(category="CanonSites")
        qs = qs.annotate(
            code_prefix=F(
                'ref_conf_site__ref_site_observation__experiment__code_prefix'
            ),
        )

        for instance in qs:
            prefix = instance.canon_site_num
            # tag = canon_name_tag_map.get(val.versioned_key, "UNDEFINED")
            so_list = SiteObservation.objects.filter(
                canon_site_conf__canon_site=instance
            )

            # tag = val.versioned_key
            tag = f"{instance.name}+{instance.version}"
            try:
                short_tag = tag.split('-')[1][1:]
                short_tag = f"{instance.code_prefix}{short_tag}"

                # memo to self: there was an elaborate scheme here to
                # catch an error if the experiment code wasn't found
                # in the metadata file. if I remember correctly, this
                # was a manifestation of a different issue altogether
                # (corrupt data?) and included here only for reporting
                # purposes

            except IndexError:
                # non-standard tag
                short_tag = tag

            self.tag_observations(
                tag,
                prefix,
                category=cat,
                site_observations=so_list,
                short_tag=short_tag,
            )

        logger.debug("canon_site objects tagged")

    def add_tags_to_conformer_sites(self, qs: QuerySet[CanonSiteConf]):
        numerators: dict[str, Generator[str, None, None]] = {}
        cat = TagCategory.objects.get(category="ConformerSites")
        qs = qs.annotate(
            code_prefix=F(
                'canon_site__ref_conf_site__ref_site_observation__experiment__code_prefix'
            ),
        )

        for instance in qs:
            if instance.canon_site.canon_site_num not in numerators.keys():
                numerators[instance.canon_site.canon_site_num] = alphanumerator()

            prefix = (
                f"{instance.canon_site.canon_site_num}"
                + f"{next(numerators[instance.canon_site.canon_site_num])}"
            )

            so_list = instance.siteobservation_set.all()
            # same comment as for canon sites, there was a lot of
            # error handling for when observations were'f found, but
            # I'm pretty sure that was broken data

            tag = instance.name
            try:
                short_tag = instance.name.split('-')[1][1:]
                short_tag = f"{instance.code_prefix}{short_tag}"
            except IndexError:
                short_tag = tag

            self.tag_observations(
                tag,
                prefix,
                category=cat,
                site_observations=so_list,
                hidden=True,
                short_tag=short_tag,
            )

        logger.debug("conf_site objects tagged")

    def add_tags_to_quatassemblies(self, qs: QuerySet[QuatAssembly]):
        cat = TagCategory.objects.get(category="Quatassemblies")

        for instance in qs:
            prefix = f"A{instance.assembly_num}"
            tag = instance.name
            so_list = SiteObservation.objects.filter(
                xtalform_site__xtalform__in=XtalformQuatAssembly.objects.filter(
                    quat_assembly=instance
                ).values("xtalform")
            )
            self.tag_observations(
                tag,
                prefix,
                category=cat,
                site_observations=so_list,
            )

        logger.debug("quat_assembly objects tagged")

    def add_tags_to_xtalforms(self, qs: QuerySet[Xtalform]):
        cat = TagCategory.objects.get(category="Crystalforms")

        for instance in qs:
            prefix = f"F{instance.xtalform_num}"
            so_list = SiteObservation.objects.filter(xtalform_site__xtalform=instance)
            tag = instance.name

            self.tag_observations(
                tag,
                prefix,
                category=cat,
                site_observations=so_list,
                clean_ids=False,
            )

        logger.debug("xtalform objects tagged")

    def add_tags_to_xtalformsites(self, qs: QuerySet[XtalformSite]):
        cat = TagCategory.objects.get(category="CrystalformSites")
        qs = qs.annotate(
            code_prefix=F(
                'canon_site__ref_conf_site__ref_site_observation__experiment__code_prefix'
            ),
        )
        for instance in qs:
            prefix = (
                f"F{instance.xtalform.xtalform_num}" + f"{instance.xtalform_site_num}"
            )

            so_list = instance.siteobservation_set.all()
            tag = f"{instance.xtalform_site_id}/{instance.version}"
            try:
                # remove protein name and 'x'
                short_tag = instance.xtalform_site_id.split('-')[1][1:]
                short_tag = f"{instance.code_prefix}{short_tag}"
            except IndexError:
                short_tag = tag

            self.tag_observations(
                tag,
                prefix,
                category=cat,
                site_observations=so_list,
                hidden=True,
                short_tag=short_tag,
            )

        logger.debug("xtalform_sites objects tagged")

    # took a shortcut that seems to be the long way around in hindsight
    # TODO:
    # - change the methods to accept querysets instead of pk list
    # - add umbrella method to be called from target_loader
    # - I THINK it should only accept so qs. and not just that, but new ones
    # - this way it doesn't retag existing observations
    # (although that doesn't have seem to have been a problem)

    # wasn't a problem because checked if tag exists

    def tag_new_site_observations(
        self,
        site_observations: QuerySet[SiteObservation],
        new_observation_tag: str,
    ):
        cs_qs = CanonSite.objects.filter(
            pk__in=site_observations.values('canon_site_conf__canon_site')
        )
        self.add_tags_to_canon_sites(qs=cs_qs)

        cf_qs = CanonSiteConf.objects.filter(
            pk__in=site_observations.values('canon_site_conf')
        )
        self.add_tags_to_conformer_sites(qs=cf_qs)

        qa_qs = QuatAssembly.objects.filter(
            pk__in=XtalformQuatAssembly.objects.filter(
                xtalform__in=site_observations.values('xtalform_site__xtalform')
            ).values('quat_assembly')
        )

        self.add_tags_to_quatassemblies(qs=qa_qs)

        xf_qs = Xtalform.objects.filter(
            pk__in=site_observations.values('xtalform_site__xtalform')
        )
        self.add_tags_to_xtalforms(qs=xf_qs)

        xs_qs = XtalformSite.objects.filter(
            pk__in=site_observations.values('xtalform_site')
        )
        self.add_tags_to_xtalformsites(qs=xs_qs)

        self.tag_observations(
            new_observation_tag,
            "",
            category=TagCategory.objects.get(category="Other"),
            site_observations=site_observations,
            clean_ids=False,
        )

        self.tag_all(site_observations)

    def tag_all(self, site_observations: QuerySet[SiteObservation]) -> None:
        """Tag observations with the 'All' tag of their side."""
        for hit, observations in (
            (True, site_observations.filter(experiment__isnull=False)),
            (False, site_observations.filter(experiment__isnull=True)),
        ):
            if not observations.exists():
                continue
            template = TagTemplate.objects.get(
                category__category__in=ALL_CATEGORIES, category__is_hit=hit
            )
            so_tag = template_tag(self.target, template)
            so_tag.site_observations.add(*observations)

    def tag_new_designs(
        self,
        site_observations: QuerySet[SiteObservation],
        design_props: dict[int, dict[str, Any]],
    ) -> list[str]:
        """Tag the designs of a computed set upload.

        Only design tags: 'All' and the ones from the upload properties.
        The XCA and upload tags tag_new_site_observations creates are hit
        tags. Returns warnings, see tag_designs.
        """
        self.tag_all(site_observations)
        return self.tag_designs(design_props)

    def tag_designs(self, design_props: dict[int, dict[str, Any]]) -> list[str]:
        """Assign ontology design tags from computed set upload properties.

        design_props maps observation pk to its DESIGN_TAG_FIELDS
        values. Returns warnings about values not in DESIGN_TAG_RULES.
        """
        warnings: list[str] = []
        tagged: dict[tuple[str, str], list[int]] = {}
        for so_pk, props in design_props.items():
            tags, unknown = match_design_tags(props)
            warnings.extend(unknown)
            for key in tags:
                tagged.setdefault(key, []).append(so_pk)

        for (category, name), so_pks in tagged.items():
            so_tag = get_template_tag(self.target, category, name)
            so_tag.site_observations.add(*so_pks)

        return sorted(set(warnings))

    # def tag_virtual_observations(self, site_observations: QuerySet[SiteObservation]):
    #     logger.debug('incoming virtual observations for tagging: %s, %s', site_observations.count(), site_observations)
    #     cs_qs = CanonSite.objects.filter(
    #         pk__in=site_observations.values('canon_site_conf__canon_site')
    #     )
    #     self.add_tags_to_canon_sites(qs=cs_qs)

    #     cf_qs = CanonSiteConf.objects.filter(
    #         pk__in=site_observations.values('canon_site_conf')
    #     )
    #     self.add_tags_to_conformer_sites(qs=cf_qs)

    #     qa_qs = QuatAssembly.objects.filter(
    #         pk__in=XtalformQuatAssembly.objects.filter(
    #             xtalform__in=site_observations.values('xtalform_site__xtalform')
    #         ).values('quat_assembly')
    #     )

    #     self.add_tags_to_quatassemblies(qs=qa_qs)

    #     xf_qs = Xtalform.objects.filter(
    #         pk__in=site_observations.values('xtalform_site__xtalform')
    #     )
    #     self.add_tags_to_xtalforms(qs=xf_qs)

    #     xs_qs = XtalformSite.objects.filter(
    #         pk__in=site_observations.values('xtalform_site')
    #     )
    #     self.add_tags_to_xtalformsites(qs=xs_qs)

    def tag_observations(
        self,
        tag: str,
        prefix: str,
        category: TagCategory,
        site_observations: QuerySet[SiteObservation],
        hidden: bool = False,
        short_tag: str | None = None,
        clean_ids: bool = True,
    ) -> None:
        """Tag observations directly with the given tag.

        Only the observations of the category's side are tagged: the
        XCA querysets collect everything in a site or crystalform,
        designs included.
        """
        site_observations = site_observations.filter(
            experiment__isnull=not category.is_hit
        )
        try:
            # memo to self: description is set to tag, but there's
            # no fk to tag, instead, tag has a fk to
            # group. There's no uniqueness requirement on
            # description so there's no certainty that this will
            # be unique (or remain searchable at all because user
            # is allowed to change the tag name). this feels like
            # poor design but I don't understand the principles of
            # this system to know if that's indeed the case or if
            # it is in fact a truly elegant solution
            so_group = SiteObservationGroup.objects.get(
                target=self.target, description=tag
            )
        except SiteObservationGroup.DoesNotExist:
            so_group = SiteObservationGroup(target=self.target)
            so_group.save()
        except MultipleObjectsReturned:
            SiteObservationGroup.objects.filter(
                target=self.target, description=tag
            ).delete()
            so_group = SiteObservationGroup(target=self.target)
            so_group.save()

        name = f"{prefix} - {tag}" if prefix else tag
        tag = tag if short_tag is None else short_tag
        short_name = name if short_tag is None else f"{prefix} - {short_tag}"

        if clean_ids:
            tag = clean_object_id(tag)
            name = clean_object_id(name)
            short_name = clean_object_id(short_name)

        # upload names are unique per template, not per target
        template = TagTemplate.for_category(category)
        try:
            so_tag = SiteObservationTag.objects.get(
                upload_name=name, target=self.target, template=template
            )
            # Tag already exists
            # Apart from the new mol_group and molecules, we shouldn't be
            # changing anything.
            so_tag.mol_group = so_group
        except SiteObservationTag.DoesNotExist:
            so_tag = SiteObservationTag(
                tag=tag,
                tag_prefix=prefix,
                upload_name=name,
                template=template,
                target=self.target,
                mol_group=so_group,
                hidden=hidden,
                short_tag=short_name,
            )

        so_tag.save()

        so_group.site_observation.add(*site_observations)
        so_tag.site_observations.add(*site_observations)
