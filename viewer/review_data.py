"""Everything Design Review reads for one target, in one go (m2ms-2474).

The frontend used to collect scores one observation and one compound at
a time, and grades by paging through every status the user can see. These
return a target's scores and its grades whole, each in a single query,
as plain values: no serializer per row, no structures.

Access to the target is the caller's business (see TargetView); nothing
here checks it, and nothing here writes.
"""

from django.db.models import F, Q

from viewer.models import (
    ComputedSetSiteObservation,
    Result,
    ResultProperty,
    SiteObservation,
    SiteObservationQualityStatus,
    Target,
)

DEFINITION_FIELDS = ("id", "result_property", "data_type", "unit")

RECORD_FIELDS = (
    "id",
    "result_property",
    "site_observation",
    "compound",
    "computed_set",
    "result_upload",
    "experiment",
    "raw_value",
    "float_value",
    "int_value",
    "text_value",
    "link_value",
    "numeric_modifier",
    "parsing_error",
)

# as SiteObservationQualityStatusSerializer
GRADE_FIELDS = (
    "id",
    "site_observation",
    "status",
    "main_status",
    "user",
    "username",
    "first_name",
    "last_name",
    "timestamp",
    "auto_assigned",
    "comment",
)


def review_scores(target: Target) -> dict:
    """The target's score definitions, values or not, and its scores.

    A score is the target's when its property is: properties are created
    per target, by both the computed set and the assay upload. As a
    guard, one whose set belongs to another target isn't. Scores with no
    set at all (left so by the tag revert where migration 0182 couldn't
    tell which set they came from) still belong to their property's target.

    Every Result join here is to-one, so no row repeats.
    """
    definitions = ResultProperty.objects.filter(target=target).order_by("id")
    records = (
        Result.objects.filter(result_property__target=target)
        .filter(Q(computed_set__isnull=True) | Q(computed_set__target=target))
        .order_by("id")
    )
    return {
        "target_id": target.pk,
        "definitions": list(definitions.values(*DEFINITION_FIELDS)),
        "records": list(records.values(*RECORD_FIELDS)),
    }


def target_observations(target: Target):
    """IDs of the target's observations, as the observations API counts
    them: a crystal's by its upload, a design's by any set it is in.
    """
    in_sets = ComputedSetSiteObservation.objects.filter(
        computed_set__target=target
    ).values("site_observation")
    return SiteObservation.objects.filter(
        Q(experiment__experiment_upload__target=target)
        | Q(experiment__isnull=True, pk__in=in_sets)
    ).values("pk")


def review_grades(target: Target) -> dict:
    """Every quality status of the target's observations, history and
    personal grades included, newest first.

    Membership is a subquery, so a design in several sets doesn't repeat
    its statuses.
    """
    grades = (
        SiteObservationQualityStatus.objects.filter(
            site_observation__in=target_observations(target)
        )
        .annotate(
            username=F("user__username"),
            first_name=F("user__first_name"),
            last_name=F("user__last_name"),
        )
        .order_by("-timestamp", "-id")
    )
    return {
        "target_id": target.pk,
        "results": list(grades.values(*GRADE_FIELDS)),
    }
