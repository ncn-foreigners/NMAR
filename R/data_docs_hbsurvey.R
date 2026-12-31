#' Polish Household Budget Survey 2005
#'
#' Household budget survey data from 2005 from Poland, to be used as a population in
#' simulations: draw samples, generate nonresponse and compare estimates with the values in
#' the whole data set.
#'
#' The data contain the 32,451 households with complete data. 36 households without
#' \code{noper}, \code{income} and \code{expenditure} were removed. There are no survey
#' weights, so the means of the data are not estimates for households in Poland.
#'
#' In 200 samples of 3,000 households with nonresponse as in the example (63\% response), the
#' mean of \code{log(expenditure)} among respondents was too low by 0.099. The bias of
#' \code{\link{method_calib}}, \code{\link{method_exptilt}} and \code{\link{method_selection}} was
#' between -0.001 and 0.003, and 95\% intervals covered the mean of the population in 93.5\% to
#' 94\% of the samples.
#'
#' @keywords dataset
#' @format A data frame with 32,451 rows and 13 columns. Levels of factors begin with the code
#'   of the survey, for example \code{"6. Rural"}.
#' \describe{
#'   \item{class}{Factor, class of locality: number of inhabitants of towns in thousands (T),
#'     from \code{"1. 500T +"} to \code{"5. - 20T"} (below 20 thousand), and
#'     \code{"6. Rural"}.}
#'   \item{voi}{Factor, voivodeship: 16 levels with the code of the TERYT register and the
#'     Polish name without Polish letters, for example \code{"30. wielkopolskie"}.}
#'   \item{bio}{Factor, biological type of the household: married couples by the number of
#'     dependent children (1 to 5), mother (6) or father (7) with dependent children, others
#'     (8), including single persons.}
#'   \item{type}{Factor, socio-economic group: employees (1), farmers (2), self-employed (3),
#'     retirees (4), pensioners (5), others (6).}
#'   \item{d345}{Factor, gas: from a network (1), from a cylinder (2), no gas (3).}
#'   \item{d347}{Factor, heating: central heating from a network (1), heated locally (2),
#'     solid fuel (3), electric stoves (4), others (5).}
#'   \item{d348}{Factor, phone: yes (1), no (2).}
#'   \item{d36}{Floor area of the dwelling in square metres.}
#'   \item{d38}{Number of rooms. It is 0 in 47 rows.}
#'   \item{d61}{Factor, material situation of the household, from \code{"1. Very good"} to
#'     \code{"5. Very bad"}.}
#'   \item{noper}{Average number of persons in the household during the month of the survey.
#'     Persons who joined or left the household in that month count for a part of it, so the
#'     number is not whole in 112 rows.}
#'   \item{income}{Available income of the household in PLN. It is negative in 131 rows.}
#'   \item{expenditure}{Expenditure of the household in PLN, always positive.}
#' }
#' @seealso \code{\link{riddles_case1}}, \code{\link{voting}}
#' @source Household Budget Survey 2005, Statistics Poland. A description of the survey is
#'   at \url{https://catalog.ihsn.org/catalog/2924}. The file is in
#'   \url{https://github.com/ncn-foreigners/NMAR/issues/79}.
#' @examples
#' pop <- transform(hbsurvey, y = log(expenditure), N = nrow(hbsurvey))
#'
#' # a sample of 3000 households; households with high expenditure respond less often
#' set.seed(1)
#' s <- pop[sample(nrow(pop), 3000), ]
#' s$y[runif(3000) > plogis(6.5 - 0.8 * s$y)] <- NA
#' c(population = mean(pop$y), respondents = mean(s$y, na.rm = TRUE))
#'
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   des <- survey::svydesign(ids = ~1, fpc = ~N, data = s)
#'   nmar(y ~ type + d36 + d61 + noper | noper, data = des, method = method_calib())
#' }
"hbsurvey"
