# data/hbsurvey.rda from households.xlsx, the file of
# https://github.com/ncn-foreigners/NMAR/issues/79 (SHA-256 starts with 7ebbb301d81cbd70).
# Usage, in the folder of the package: Rscript data-raw/hbsurvey.R <path to households.xlsx>
# Needs readxl.
file <- commandArgs(TRUE)[1L]
hbsurvey <- as.data.frame(readxl::read_excel(file, "households", guess_max = 1e5))
labels <- as.data.frame(suppressMessages(readxl::read_excel(file, "description")))
names(labels) <- c("variable", "code", "label")
labels$variable <- labels$variable[!is.na(labels$variable)][cumsum(!is.na(labels$variable))]

# 36 households without noper, income and expenditure
hbsurvey <- hbsurvey[stats::complete.cases(hbsurvey), ]
rownames(hbsurvey) <- NULL

# names of the voivodeships without Polish letters, two typing errors
labels$label <- trimws(gsub("of of", "of", labels$label, fixed = TRUE))
labels$label <- chartr("\u0105\u0107\u0119\u0142\u0144\u00f3\u015b\u017a\u017c",
                       "acelnoszz", labels$label)
for (v in unique(labels$variable)) {
  l <- labels[labels$variable == v, ]
  x <- as.character(hbsurvey[[v]])
  stopifnot(all(x %in% l$code))
  hbsurvey[[v]] <- factor(x, l$code, paste0(l$code, ". ", l$label))
}
stopifnot(nrow(hbsurvey) == 32451L, !anyNA(hbsurvey))
save(hbsurvey, file = "data/hbsurvey.rda", compress = "xz", version = 2)
