#===============================================================================
# 01_extract_cohort_RHC.R
# Builds the analysis file of the second application from the public database
# of the Hospital Cancer Registry of Sao Paulo (RHC/FOSP), file
# RHC_2000_2025_GERAL.zip (dBASE file RHC_2000_2025_GERAL.DBF, ~2.8 GB).
# The DBF is read sequentially in blocks (no need to load it into memory).
#
# Cohort: invasive cutaneous melanoma (topography C44, ICD-O-3 morphology
# 8720-8790, behaviour /3), microscopic confirmation, age >= 18, clinical
# stage II-IV, diagnosed 2000-2010, follow-up time > 0.
# Event: ULTINFO = 3 (death from cancer); ULTINFO 1, 2, 4 are censored.
#===============================================================================
zip_file <- "RHC_2000_2025_GERAL.zip"          # path to the downloaded file
dbf_name <- "RHC_2000_2025_GERAL.DBF"
out_csv  <- "data/melanoma_RHC_SP_2000_2010_stageII_IV.csv"

con <- unz(zip_file, dbf_name, open = "rb")
hdr <- readBin(con, "raw", 32)
le  <- function(r) sum(as.integer(r) * 256^(seq_along(r) - 1))
nrec <- le(hdr[5:8]); hlen <- le(hdr[9:10]); rlen <- le(hdr[11:12])
fd <- readBin(con, "raw", hlen - 32)
fields <- list(); off <- 1
for (i in seq(1, length(fd) - 1, by = 32)) {
  if (fd[i] == as.raw(0x0D)) break
  nm <- rawToChar(fd[i:(i + 10)][fd[i:(i + 10)] != as.raw(0)])
  ln <- as.integer(fd[i + 16])
  fields[[nm]] <- c(off + 1, off + ln); off <- off + ln   # +1: deletion flag
}
keep <- c("INSTITU", "IDADE", "SEXO", "TOPOGRUP", "MORFO", "BASEDIAG", "ECGRUP",
          "DTDIAG", "DTULTINFO", "ULTINFO", "CATEATEND", "CIRURGIA", "QUIMIO",
          "RADIO", "IMUNO", "PERDASEG")
get_field <- function(m, nm) {
  r <- fields[[nm]]
  trimws(iconv(apply(m[, r[1]:r[2], drop = FALSE], 1, rawToChar), "latin1", "UTF-8"))
}
block <- 20000; res <- list(); done <- 0
while (done < nrec) {
  k <- min(block, nrec - done)
  m <- matrix(readBin(con, "raw", k * rlen), nrow = k, byrow = TRUE)
  done <- done + k
  topo <- get_field(m, "TOPOGRUP"); morfo <- get_field(m, "MORFO")
  sel <- topo == "C44" & substr(morfo, 1, 3) %in% as.character(872:879)
  if (any(sel)) res[[length(res) + 1]] <-
    as.data.frame(setNames(lapply(keep, function(nm) get_field(m[sel, , drop = FALSE], nm)), keep),
                  stringsAsFactors = FALSE)
}
close(con)
c44 <- do.call(rbind, res)
cat("Cutaneous melanoma records (C44, 8720-8790):", nrow(c44), "\n")

d <- subset(c44, substr(MORFO, 5, 5) == "3");          cat("invasive:", nrow(d), "\n")
d <- subset(d, BASEDIAG == "3");                       cat("microscopic confirmation:", nrow(d), "\n")
d$age <- suppressWarnings(as.numeric(d$IDADE)); d <- subset(d, !is.na(age) & age >= 18)
cat("age >= 18:", nrow(d), "\n")
d <- subset(d, ECGRUP %in% c("I", "II", "III", "IV")); cat("stage I-IV known:", nrow(d), "\n")
d$dd <- as.Date(d$DTDIAG, "%Y%m%d"); d$du <- as.Date(d$DTULTINFO, "%Y%m%d")
d <- subset(d, !is.na(dd) & !is.na(du))
d$time <- as.numeric(d$du - d$dd) / 365.25
d <- subset(d, time > 0);                               cat("follow-up > 0:", nrow(d), "\n")
d$year_diag <- as.integer(format(d$dd, "%Y"))
d <- subset(d, year_diag >= 2000 & year_diag <= 2010 & ECGRUP %in% c("II", "III", "IV"))
cat("final cohort (stage II-IV, 2000-2010):", nrow(d), "\n")

d <- d[order(d$dd), ]
m4 <- substr(d$MORFO, 1, 4)
out <- data.frame(
  id = seq_len(nrow(d)), institution = d$INSTITU, age = d$age,
  sex = ifelse(d$SEXO == "1", "male", ifelse(d$SEXO == "2", "female", NA)),
  stage = d$ECGRUP,
  histology = ifelse(m4 == "8743", "superficial_spreading", ifelse(m4 == "8721", "nodular",
              ifelse(m4 == "8744", "acral_lentiginous", ifelse(m4 == "8742", "lentigo_maligna", "other_NOS")))),
  year_diag = d$year_diag,
  payer = c("1" = "private_insurance", "2" = "SUS", "3" = "private")[d$CATEATEND],
  surgery = as.numeric(d$CIRURGIA), chemo = as.numeric(d$QUIMIO),
  radio = as.numeric(d$RADIO), immuno = as.numeric(d$IMUNO),
  time = round(d$time, 4), event = as.integer(d$ULTINFO == "3"),
  event_any_death = as.integer(d$ULTINFO %in% c("3", "4")),
  status_last = c("1" = "alive_with_cancer", "2" = "alive", "3" = "death_cancer", "4" = "death_other")[d$ULTINFO],
  lost_followup = suppressWarnings(as.numeric(d$PERDASEG)))
rownames(out) <- NULL
dir.create("data", showWarnings = FALSE)
write.csv(out, out_csv, row.names = FALSE)
