#' Polish Household Budget Data with Simulated Nonignorable Nonresponse
#'
#' Households of the Polish Household Budget Survey 2005 with simulated nonresponse in the
#' expenditure.
#'
#' The study variable \code{y_exp} is the expenditure divided by its mean. Households
#' respond with probability \code{resp = plogis(1 - 0.6 * y_exp)}, and \code{y_exp_miss} is
#' \code{NA} for those that did not respond. Nonresponse is nonignorable, because its
#' probability depends on the study variable itself.
#'
#' The data are not a random sample of the survey. They contain 19,330 of the 32,451
#' households with complete data: those that responded when the same nonresponse model was
#' applied for the first time. Households with high expenditure are underrepresented, with a
#' mean of 1780 PLN instead of 2013 PLN. Use the data to compare estimates with
#' \code{y_exp}, not to describe households in Poland.
#'
#' @keywords dataset
#' @format A data frame with 19,330 rows and 17 columns:
#' \describe{
#'   \item{class}{Size of the locality: 1 = town with 500 thousand inhabitants or more,
#'     2 = 200 to 500 thousand, 3 = 100 to 200 thousand, 4 = 20 to 100 thousand,
#'     5 = town below 20 thousand, 6 = village.}
#'   \item{voi}{Voivodeship, two-digit code of the TERYT register: 02 = Lower Silesia,
#'     04 = Kuyavia-Pomerania, 06 = Lublin, 08 = Lubusz, 10 = Lodz, 12 = Lesser Poland,
#'     14 = Masovia, 16 = Opole, 18 = Subcarpathia, 20 = Podlaskie, 22 = Pomerania,
#'     24 = Silesia, 26 = Holy Cross, 28 = Warmia-Masuria, 30 = Greater Poland,
#'     32 = West Pomerania.}
#'   \item{bio}{Type of household: married couple without children (1), with 1 child (2),
#'     2 children (3), 3 children (4), 4 or more children (5), mother with children (6),
#'     father with children (7), other, including single persons (8).}
#'   \item{type}{Socio-economic group: employees (1), farmers (2), self-employed (3),
#'     retirees (4), pensioners (5), others (6).}
#'   \item{d345}{Gas: from a network (1), from a cylinder (2), no gas (3).}
#'   \item{d347}{Heating: central heating from a network (1), heated locally (2), solid
#'     fuel (3), electric stoves (4), others (5).}
#'   \item{d348}{Phone: yes (1), no (2).}
#'   \item{d36}{Floor area of the dwelling in square metres.}
#'   \item{d38}{Number of rooms.}
#'   \item{d61}{Material situation of the household: very good (1), good (2), medium (3),
#'     bad (4), very bad (5).}
#'   \item{noper}{Number of persons in the household. It is not a whole number in 66 rows.}
#'   \item{income}{Available income of the household in PLN. It is negative in 83 rows.}
#'   \item{expenditure}{Expenditure of the household in PLN.}
#'   \item{y_exp}{The complete study variable: expenditure divided by its mean.}
#'   \item{resp}{The true response probability, \code{plogis(1 - 0.6 * y_exp)}.}
#'   \item{R}{The simulated response indicator: 1 = response, 0 = nonresponse.}
#'   \item{y_exp_miss}{The observed study variable: \code{y_exp}, and \code{NA} in the 7,778
#'     rows with \code{R = 0}.}
#' }
#' @seealso \code{\link{riddles_case1}}, \code{\link{voting}}
#' @source Household Budget Survey 2005, Statistics Poland. A description of the survey is
#'   at \url{https://catalog.ihsn.org/catalog/2924}.
"polish_households"
