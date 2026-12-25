#' Polish Household Budget Data with Simulated Nonignorable Nonresponse
#'
#' Household budgets in Poland in 2005 with simulated nonresponse in the expenditure. The
#' data come from the dataset \code{h05} of the package \code{RClas}, without the rows that
#' had missing values.
#'
#' The study variable \code{y_exp} is the expenditure divided by its mean. Households
#' respond with probability \code{resp = plogis(1 - 0.6 * y_exp)}, and \code{y_exp_miss} is
#' \code{NA} for those that did not respond. Nonresponse is nonignorable, because its
#' probability depends on the study variable itself.
#'
#' The survey is the Household Budget Survey 2005 of Statistics Poland (GUS). The codes of
#' \code{voi} and \code{class} are those of its data dictionary. \code{bio}, \code{type},
#' \code{d36}, \code{d38} and \code{d61} have other names there and were identified by their
#' values.
#'
#' @keywords datasets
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
#'   \item{type}{Socio-economic group: employees (1), farmers (2), self-employed (3), old-age
#'     pensioners (4), disability pensioners (5), other sources of income (6). The data
#'     dictionary has one group of pensioners; the split into 4 and 5 is inferred.}
#'   \item{d345, d347, d348}{Items of the questionnaire on the dwelling with 3, 5 and 2
#'     categories. Their labels are not available.}
#'   \item{d36}{Floor area of the dwelling in square metres.}
#'   \item{d38}{Number of rooms.}
#'   \item{d61}{Assessment of the financial situation of the household, from 1 (best) to 5
#'     (worst).}
#'   \item{noper}{Number of persons in the household. It is not a whole number in 66 rows.}
#'   \item{income}{Monthly income of the household in PLN. It is negative in 83 rows.}
#'   \item{expenditure}{Monthly expenditure of the household in PLN.}
#'   \item{y_exp}{The complete study variable: expenditure divided by its mean.}
#'   \item{resp}{The true response probability, \code{plogis(1 - 0.6 * y_exp)}.}
#'   \item{R}{The simulated response indicator: 1 = response, 0 = nonresponse.}
#'   \item{y_exp_miss}{The observed study variable: \code{y_exp}, and \code{NA} in the 7,778
#'     rows with \code{R = 0}.}
#' }
#' @seealso \code{\link{riddles_case1}}, \code{\link{voting}}
#' @source The dataset \code{h05} of the package \code{RClas}, from the Household Budget
#'   Survey 2005 of Statistics Poland (reference POL_2005_HBS_v01_M). Data dictionary:
#'   \url{https://catalog.ihsn.org/catalog/2924}.
"polish_households"
