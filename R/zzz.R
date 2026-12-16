#' Module descriptor for `jaspAnovaNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name = "jaspAnovaNg",
  version = "0.1.0",
  analyses = list(
    Anova                         = Anova,
    AnovaRepeatedMeasures         = AnovaRepeatedMeasures,
    Ancova                        = Ancova,
    Manova                        = Manova,
    AnovaBayesian                 = AnovaBayesian,
    AnovaRepeatedMeasuresBayesian = AnovaRepeatedMeasuresBayesian,
    AncovaBayesian                = AncovaBayesian
  )
)
