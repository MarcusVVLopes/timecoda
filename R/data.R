#' Simulated 24-hour time-use dataset
#'
#' A simulated dataset of daily movement-behaviour compositions for 300
#' individuals, used in place of real data by the `timecoda` examples and
#' tests. The four behaviour parts sum exactly to 1440 minutes (24 h) for
#' every individual, and the outcomes are generated with a compositional
#' effect (more moderate-to-vigorous activity and sleep lower adiposity; more
#' sedentary time raises it).
#'
#' The data carry no substantive interpretation and serve only to exercise the
#' package's linear, logistic, Cox, ordinal, multinomial and multilevel paths.
#'
#' @format A data frame with 300 rows and 13 variables:
#' \describe{
#'   \item{id}{Participant identifier (`"p001"` to `"p300"`).}
#'   \item{sex}{Grouping factor, `"female"`/`"male"` (for ternary colouring and
#'     as a covariate).}
#'   \item{school}{Clustering factor with 10 levels (`"school01"` to
#'     `"school10"`), for multilevel/mixed (`lme4`) models.}
#'   \item{region}{Coarser clustering factor with 3 levels (`"A"`/`"B"`/`"C"`)
#'     that nests `school` deterministically (schools 01 to 03 in `"A"`, 04 to
#'     06 in `"B"`, 07 to 10 in `"C"`), for a model with several random
#'     intercepts (`random = c("region", "school")`).}
#'   \item{MVPA}{Moderate-to-vigorous physical activity (minutes/day).}
#'   \item{LPA}{Light physical activity (minutes/day).}
#'   \item{SB}{Sedentary behaviour (minutes/day).}
#'   \item{SPT}{Sleep period time (minutes/day).}
#'   \item{zbmi}{Continuous outcome: body-mass-index z-score.}
#'   \item{obesity}{Binary outcome factor, `"no"`/`"yes"`.}
#'   \item{time}{Survival outcome: follow-up time, in months, to onset of
#'     obesity or censoring.}
#'   \item{event}{Survival outcome: obesity-onset indicator
#'     (`1` = onset, `0` = censored).}
#'   \item{grade}{Ordinal outcome: an ordered academic-achievement band,
#'     `"below" < "expected" < "above"` (tertiles of a composition-driven latent
#'     score). Used by the ordinal model path and, coerced to an unordered
#'     factor, by the multinomial path.}
#' }
#'
#' @source Simulated; see `data-raw/timeuse.R` for the generating script and
#'   random seed.
"timeuse"

#' Simulated repeated 24-hour time-use dataset
#'
#' A simulated dataset of daily movement-behaviour compositions of 240
#' children in 20 schools, each measured at up to three waves, used in place of
#' real data by the examples and tests of [comp_dv()] with `random`. The four
#' behaviour parts sum exactly to 1440 minutes (24 h) in every row. About one
#' child-wave in ten is missing, so a child has one to three rows and the
#' groups are unbalanced.
#'
#' The compositions are generated on their pivot coordinates from fixed
#' effects of wave, sex and zbmi, a random intercept per school and per child
#' on every coordinate, and a residual per row, each multivariate normal across
#' the coordinates. `comp_dv(random = c("school", "id"))` fits this model. The
#' data carry no substantive interpretation.
#'
#' @format A tibble with 650 rows and 9 variables:
#' \describe{
#'   \item{school}{School identifier, a factor with 20 levels (`"school01"`
#'     to `"school20"`).}
#'   \item{id}{Child identifier, a factor with 240 levels (`"c001"` to
#'     `"c240"`), unique across schools: each child belongs to one school.}
#'   \item{wave}{Measurement wave, a factor with levels `"T1"`, `"T2"` and
#'     `"T3"`.}
#'   \item{sex}{Factor, `"female"`/`"male"`.}
#'   \item{zbmi}{Body-mass-index z-score at the first wave, the same in every
#'     row of a child.}
#'   \item{SPT}{Sleep period time (minutes/day).}
#'   \item{SB}{Sedentary behaviour (minutes/day).}
#'   \item{LPA}{Light physical activity (minutes/day).}
#'   \item{MVPA}{Moderate-to-vigorous physical activity (minutes/day).}
#' }
#'
#' @source Simulated; see `data-raw/timeuse_waves.R` for the generating script
#'   and random seed.
"timeuse_waves"
