# Every tag has a template since 0177, and the category comes from it,
# so the tag's own category column goes. So does meta_category, it
# marked tags as lhs/rhs, which is now the category's is_hit.
# SessionProjectTag was never used (no rows on any stack), removed with
# them.

import django.db.models.deletion
from django.db import migrations, models


class Migration(migrations.Migration):

    dependencies = [
        ("viewer", "0177_seed_tag_ontology"),
    ]

    operations = [
        migrations.AlterField(
            model_name="siteobservationtag",
            name="template",
            field=models.ForeignKey(
                on_delete=django.db.models.deletion.PROTECT,
                to="viewer.tagtemplate",
            ),
        ),
        migrations.RemoveField(
            model_name="siteobservationtag",
            name="category",
        ),
        migrations.RemoveField(
            model_name="siteobservationtag",
            name="meta_category",
        ),
        migrations.DeleteModel(
            name="SessionProjectTag",
        ),
    ]
