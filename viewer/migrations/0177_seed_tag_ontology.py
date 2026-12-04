# Seeds the tag ontology (m2ms-2435).
#
# The ontology is the data structure below, edit it when the spec
# changes. Syncing is idempotent (update_or_create on natural keys), so
# while this migration is unreleased it can be edited and re-applied by
# migrating back to 0176 and forward again. Once released, copy the
# structure and the sync into a new migration instead.
#
# Nothing is ever deleted by the sync: removing an entry from here
# leaves the existing row in place.
#
# Every tag gets a TagTemplate, which is where its category comes from.
# The ONTOLOGY tags are templates of their own, every other category
# gets one generic template, named after it, that all its tags share.
# The generic templates of EXTENDABLE categories are extendable. Existing
# tags are linked to theirs here, 0178 then drops the tag's own
# category column.

from django.db import migrations

HITS = "HITS"
DESIGNS = "DESIGNS"

# TagCategory.is_hit of the two sides
IS_HIT = {HITS: True, DESIGNS: False}

# Ontology tags (their templates), as side -> category -> [(name, description)]
ONTOLOGY = {
    HITS: {
        "All data": [
            ("All", "This contains all the associated hit data"),
        ],
        "Data type": [
            ("Fragment screen", "These data contain fragment screen compounds"),
            (
                "PDB fragment screen",
                "These data are from the PDB and contain fragment screen compounds",
            ),
            # NB! descriptions of the two hit-to-lead tags look swapped in
            # the spec, copied verbatim
            ("Hit-to-lead", "These data are from the PDB and contain hit-to-lead compounds"),
            ("PDB hit-to-lead", "These data contain hit-to-lead compounds"),
        ],
        "Library": [
            ("DSI poised", None),
            ("Life chemicals II", None),
            ("Life chemicals III", None),
        ],
        "DMTA cycle": [
            ("Cycle01", "These data were generated during DMTA cycle01"),
            ("Cycle02", "These data were generated during DMTA cycle02"),
            ("Cycle03", "These data were generated during DMTA cycle03"),
        ],
        "Release": [
            ("Unreleased", "These data are only available on Fragalysis"),
            ("Deposited", "These data are available on Fragalysis and the PDB"),
        ],
    },
    DESIGNS: {
        # category names are unique, the spec has 'All data' on both
        # sides
        "All designs": [
            ("All", "This contains all the associated hit data"),
        ],
        "Compound": [
            ("Building block", "These compounds are used for chemical synthesis"),
            ("Product", "These compounds are the results of a chemical synthesis"),
            ("Catalogue", "These compounds are available/came from a catalogue"),
        ],
        "Pose": [
            # NB! description copied verbatim from the spec, looks wrong
            ("Scaffold", "This contains all the associated hit data"),
            ("Elaboration", "A compound designed by elaborating a scaffold"),
            ("Cycle01", "This pose was generated during DMTA cycle01"),
            ("Cycle02", "This pose was generated during DMTA cycle02"),
            ("Cycle03", "This pose was generated during DMTA cycle03"),
            ("Cycle04", "This pose was generated during DMTA cycle04"),
            ("Cycle05", "This pose was generated during DMTA cycle05"),
        ],
        "Enumeration Method": [
            ("Fragmenstein", "XChem's implementation of Fragmenstein combine"),
            ("Knitwork pure", "XChem's implementation of Knitwork pure merges"),
            ("Knitwork impure", "XChem's implementation of Knitwork impure merges"),
            ("TERASS", "XChem's implementation of TERASS"),
            ("Syndirella", "XChem's implementation of Syndirella"),
        ],
        "Pose Method": [
            ("Fragmenstein", "XChem's implementation of Fragmenstein placement"),
            (
                "GNINA",
                "GNINA virtual screen OR GNINA minimisation of another"
                + " <Pose Method> if the design is tagged with another <Pose Method>",
            ),
            ("MoCASSIn", "XChem's implementation of MoCASSIn placement"),
            ("TERASS", "XChem's implementation of TERASS"),
        ],
    },
}

# Categories whose tags users create per target (their templates are
# extendable), as side -> [category]. The spec's Crystalform category is
# the existing loader generated 'Crystalforms', not repeated here. The
# spec has 'User defined' on both sides too. Its Site category was
# dropped, the loader's CanonSites tags (with aliases) do that job
EXTENDABLE = {
    HITS: ["User defined"],
    DESIGNS: ["User defined designs"],
}

# Categories that predate the ontology, used to come from the
# tagcategories.json fixture, which loaddata reapplied by pk on every
# stack start. They're created here instead (fresh database), as
# name -> colour. Like all the pre-ontology categories, and their tags,
# they're hit categories. 'Pose' was in the fixture too, it's in
# REUSED_CATEGORIES
PREEXISTING_CATEGORIES = {
    "ConformerSites": "00CC00",
    "CanonSites": "ffcc00",
    "CrystalformSites": "ff9900",
    "Quatassemblies": "00cc99",
    "Crystalforms": "ffcc00",
    "Series": "0000CC",
    "Forum": "CC0000",
    "Other": "000000",
}

# the unused pre-ontology 'Pose' category becomes the DESIGNS one
REUSED_CATEGORIES = ("Pose",)


def ontology_categories(TagCategory):
    return TagCategory.objects.filter(
        category__in=[name for categories in ONTOLOGY.values() for name in categories]
    )


def generic_templates(TagTemplate, TagCategory):
    return TagTemplate.objects.exclude(
        category__in=ontology_categories(TagCategory),
    )


def sync_ontology(apps, schema_editor):
    TagCategory = apps.get_model("viewer", "TagCategory")
    TagTemplate = apps.get_model("viewer", "TagTemplate")
    SiteObservationTag = apps.get_model("viewer", "SiteObservationTag")
    SiteObvsSiteObservationTag = apps.get_model("viewer", "SiteObvsSiteObservationTag")
    SiteObservation = apps.get_model("viewer", "SiteObservation")
    Target = apps.get_model("viewer", "Target")

    # existing categories are hit categories by default (is_hit), the
    # missing ones are created (fresh database)
    for name, colour in PREEXISTING_CATEGORIES.items():
        if not TagCategory.objects.filter(category=name).exists():
            TagCategory.objects.create(category=name, colour=colour)
    # REUSED_CATEGORIES get their side here
    for side, categories in ONTOLOGY.items():
        for category_name, tags in categories.items():
            category, _ = TagCategory.objects.update_or_create(
                category=category_name,
                defaults={"is_hit": IS_HIT[side]},
            )
            for name, description in tags:
                TagTemplate.objects.update_or_create(
                    category=category,
                    name=name,
                    defaults={"description": description},
                )

    for side, categories in EXTENDABLE.items():
        for category_name in categories:
            category, _ = TagCategory.objects.update_or_create(
                category=category_name,
                defaults={"is_hit": IS_HIT[side]},
            )
            TagTemplate.objects.update_or_create(
                category=category,
                name=category_name,
                defaults={"extendable": True},
                create_defaults={
                    "description": category.description,
                    "extendable": True,
                },
            )

    # and a (locked) generic template for every other category outside
    # the ontology
    for category in TagCategory.objects.exclude(
        pk__in=ontology_categories(TagCategory).values("pk")
    ):
        TagTemplate.objects.get_or_create(
            category=category,
            name=category.category,
            defaults={"description": category.description},
        )

    # existing tags get the template of their category
    for template in generic_templates(TagTemplate, TagCategory):
        SiteObservationTag.objects.filter(
            template__isnull=True,
            category=template.category,
        ).update(template=template)

    orphans = SiteObservationTag.objects.filter(template__isnull=True)
    if orphans.exists():
        # a tag in an ontology category that isn't one of the ontology
        # tags, there's no template it could get
        raise RuntimeError(
            "Tags in ontology categories, resolve before migrating: "
            + ", ".join(
                f"{k.pk} '{k.tag}' ({k.category.category})"
                for k in orphans.select_related("category")
            )
        )

    # and finally, tag all existing observations with 'All'. A target's
    # tag is created from the template on first use, so only where
    # there's something to tag
    for target in Target.objects.all():
        for side, observations in (
            (
                HITS,
                SiteObservation.objects.filter(
                    experiment__experiment_upload__target=target,
                ),
            ),
            (
                DESIGNS,
                SiteObservation.objects.filter(
                    experiment__isnull=True,
                    computed_set__target=target,
                ),
            ),
        ):
            pks = list(observations.values_list("pk", flat=True).distinct())
            if not pks:
                continue
            template = TagTemplate.objects.get(
                category__in=ontology_categories(TagCategory),
                category__is_hit=IS_HIT[side],
                name="All",
            )
            so_tag, _ = SiteObservationTag.objects.get_or_create(
                target=target,
                template=template,
                upload_name=template.name,
                defaults={
                    "tag": template.name,
                    "short_tag": template.name,
                    "tag_prefix": "",
                    "help_text": template.description,
                    "colour": template.colour,
                    "discourse_url": template.discourse_url,
                },
            )
            SiteObvsSiteObservationTag.objects.bulk_create(
                [
                    SiteObvsSiteObservationTag(
                        site_obvs_tag=so_tag,
                        site_observation_id=pk,
                    )
                    for pk in pks
                ],
                ignore_conflicts=True,
                batch_size=5000,
            )


def unsync_ontology(apps, schema_editor):
    TagCategory = apps.get_model("viewer", "TagCategory")
    TagTemplate = apps.get_model("viewer", "TagTemplate")
    SiteObservationTag = apps.get_model("viewer", "SiteObservationTag")
    SiteObvsSiteObservationTag = apps.get_model("viewer", "SiteObvsSiteObservationTag")

    # tags take their category back from the generic template
    for template in generic_templates(TagTemplate, TagCategory):
        SiteObservationTag.objects.filter(template=template).update(
            category_id=template.category_id,
            template=None,
        )

    # Deleted bottom-up with _raw_delete: a cascading delete() trips
    # over historical model classes when unapplying ("Cannot query
    # SiteObservationTag object: Must be SiteObservationTag instance").
    # Only the tags made from ontology templates have a template left
    db = schema_editor.connection.alias
    SiteObvsSiteObservationTag.objects.filter(
        site_obvs_tag__template__isnull=False
    )._raw_delete(db)
    SiteObservationTag.objects.filter(template__isnull=False)._raw_delete(db)
    TagTemplate.objects.all()._raw_delete(db)
    # ontology categories without tags, i.e. all but the pre-existing ones
    TagCategory.objects.exclude(
        category__in=(*PREEXISTING_CATEGORIES, *REUSED_CATEGORIES),
    ).filter(siteobservationtag__isnull=True)._raw_delete(db)
    TagCategory.objects.filter(category__in=REUSED_CATEGORIES).update(
        is_hit=True
    )


class Migration(migrations.Migration):
    dependencies = [
        ("viewer", "0176_tag_ontology"),
    ]

    operations = [
        migrations.RunPython(sync_ontology, unsync_ontology),
    ]
