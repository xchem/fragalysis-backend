from django.conf.urls import include
from django.urls import path
from rest_framework.authtoken import views as drf_views
from rest_framework.routers import DefaultRouter

from hotspots import views as hostpot_views
from hypothesis import views as hypo_views
from scoring import views as score_views
from viewer import views as viewer_views

router = DefaultRouter()
# Register the basic data
router.register("compounds", viewer_views.CompoundView, "compounds")
router.register("targets", viewer_views.TargetView, "targets")
router.register("target-blogs", viewer_views.TargetBlogView, "target-blogs")
router.register("projects", viewer_views.ProjectView)
router.register("session-projects", viewer_views.SessionProjectView)
router.register("snapshots", viewer_views.SnapshotView)
router.register("action-type", viewer_views.ActionTypeView)
router.register("session-actions", viewer_views.SessionActionsView)
router.register("snapshot-actions", viewer_views.SnapshotActionsView)
router.register("compound-identifier-types", viewer_views.CompoundIdentifierTypeView)
router.register("compound-identifiers", viewer_views.CompoundIdentifierView)

# Compounds sets
router.register("compound-sets", viewer_views.ComputedSetView)
# router.register("compound-molecules", viewer_views.ComputedMoleculesView)
# router.register("numerical-scores", viewer_views.NumericalScoreValuesView)
# router.register("text-scores", viewer_views.TextScoresView)
# router.register("compound-scores", viewer_views.CompoundScoresView, "compound-scores")
# router.register(
#     "compound-mols-scores", viewer_views.ComputedMolAndScoreView, "compound-mols-scores"
# )

# Get the derived data
router.register("vector", viewer_views.VectorsView, "vector")
router.register("graph", viewer_views.GraphView, "graph")
router.register("cmpdimg", viewer_views.CompoundImageView, "cmpdimg")
router.register("protmap", viewer_views.ProteinMapInfoView, "protmap")
router.register("protpdb", viewer_views.ProteinPDBInfoView, "protpdb")
router.register("protpdbbound", viewer_views.ProteinPDBBoundInfoView, "protpdbbound")
router.register("molprops", viewer_views.MolecularPropertiesView, "molprops")

# Hotspot maps
router.register("hotspots", hostpot_views.HotspotView)

# Register the vectors and hypothesis
router.register("interactions", hypo_views.InteractionView)
router.register("targetres", hypo_views.TargetResidueView)
router.register("interactionpoints", hypo_views.InteractionPointView)

# Register the  choices
router.register("scorechoice", score_views.ScoreChoiceView)
router.register("siteobservationchoice", score_views.SiteObservationChoiceView)
router.register("cmpdchoice", score_views.CmpdChoiceView)

# Register the scenese
router.register("viewscene", score_views.ViewSceneView)

# Register the groups
router.register("siteobservationgroup", score_views.SiteObservationGroupView)

# Get the information
router.register(
    "siteobservationannotation",
    score_views.SiteObservationAnnotationView,
    basename="siteobservationannotation",
)

# discourse posts
router.register(
    "discourse_post", viewer_views.DiscoursePostView, basename='discourse_post'
)

# Take a dictionary and return a csv
router.register("dicttocsv", viewer_views.DictToCSVView, basename='dicttocsv')

# tags
router.register("tag_category", viewer_views.TagCategoryView, basename='tag_category')
router.register(
    "siteobservation_tag",
    viewer_views.SiteObservationTagView,
    basename='siteobservation_tag',
)
router.register(
    "session_project_tag",
    viewer_views.SessionProjectTagView,
    basename='session_project_tag',
)

# Download a zip file of the requested contents
router.register(
    "target_export", viewer_views.TargetExportView, basename='target_export'
)
router.register(
    "download_structures",
    viewer_views.DownloadStructuresView,
    basename='download_structures',
)

# Experiments and Experiment (XChemAlign) upload support
router.register(
    "upload_target_experiments",
    viewer_views.UploadExperimentUploadView,
    basename='upload_target_experiments',
)
router.register(
    "validate_target_experiments",
    viewer_views.UploadExperimentValidateView,
    basename='validate_target_experiments',
)
router.register(
    "download_target_experiments",
    viewer_views.DownloadExperimentUploadView,
    basename='download_target_experiments',
)


router.register(
    "target_experiment_uploads",
    viewer_views.ExperimentUploadView,
    basename='target_experiment_uploads',
)
router.register(
    "site_observations", viewer_views.SiteObservationView, basename='site_observations'
)
router.register(
    "site_observation_ids",
    viewer_views.SiteObservationIDView,
    basename='site_observation_ids',
)
router.register(
    "site_observation_quality",
    viewer_views.SiteObservationQualityStatusView,
    basename='site_observation_quality',
)
router.register("canon_sites", viewer_views.CanonSiteView, basename='canon_sites')
router.register("experiments", viewer_views.ExperimentView, basename='experiments')
router.register(
    "canon_site_confs", viewer_views.CanonSiteConfView, basename='canon_site_confs'
)
router.register(
    "xtalform_sites", viewer_views.XtalformSiteView, basename='xtalform_sites'
)
router.register("poses", viewer_views.PoseView, basename='poses')
router.register(
    "metadata_upload", viewer_views.UploadMetadataView, basename='metadata_upload'
)
# router.register(
#     "computedset_download",
#     viewer_views.DownloadComputedSetView,
#     basename='computedset_download',
# )


router.register(
    "snapshot_screenshots",
    viewer_views.SnapshotScreenshotView,
    basename='snapshot_screenshots',
)

router.register(
    "snapshot_state", viewer_views.SnapshotStateView, basename='snapshot_state'
)

router.register(
    "assay_data_property",
    viewer_views.ResultPropertyView,
    basename='assay_data_property',
)

router.register(
    "assay_data_upload", viewer_views.UploadAssayDataView, basename='assay_data_upload'
)

router.register(
    "structure_filter",
    viewer_views.StructureFilterView,
    basename='structure_filter',
)

router.register(
    "activity_data", viewer_views.ActivityDataView, basename='activity_data'
)

router.register(
    "activity_data_curation",
    viewer_views.ActivityDataCurationView,
    basename='activity_data_curation',
)

router.register(
    "computed_inspirations",
    viewer_views.ComputedInspirationView,
    basename='computed_inspirations',
)

router.register("plot_data", viewer_views.PlotDataView, basename='plot_data')

router.register("user", viewer_views.TASStatsView, basename='user')
router.register("user_roles", viewer_views.UserRoleView, basename='user_roles')
# The members of a target access string, e.g. /api/tas/?tas=lb32627-66
router.register("tas", viewer_views.TASUsersView, basename='tas')
router.register(
    "design-review-export",
    viewer_views.DesignReviewExportView,
    basename='design_review_export',
)

# Squonk Jobs
router.register(
    "job_file_transfer", viewer_views.JobFileTransferView, basename='job_file_transfer'
)
router.register("job_callback", viewer_views.JobCallBackView, basename='job_callback')
router.register("job_config", viewer_views.JobConfigView, basename='job_config')
router.register("job_override", viewer_views.JobOverrideView, basename='job_override')
router.register("job_request", viewer_views.JobRequestView, basename="job_request")
router.register("job_access", viewer_views.JobAccessView, basename="job_access")


urlpatterns = [
    path("", include(router.urls)),
    path("auth/", drf_views.obtain_auth_token, name="auth"),
    path('token/', viewer_views.TokenView.as_view(), name="token_view"),
]
