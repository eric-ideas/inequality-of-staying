# Replication script for
#   "The Inequality of Staying: Pay Compression and Sorting Without Technological Complementarity"
#   ShangHung (Eric) Wu
#
# Run from the repository root:
#   Rscript replicate.R                         # Python from PATH ("python3")
#   PYTHON=/path/to/python3 Rscript replicate.R # a Python with numpy and scipy
#
# Steps
#   0. Setup; download the NLSY79 public-use release if it is not already in data/raw/
#   1. Build the analysis samples from the raw NLSY79 data
#   2. Empirical results (Tables 1-2, the data columns of Tables 3-4, Figure 1, Appendix B)
#   3. Alternative models compared with the data (calibration footnote, Figure B2)
#   4. Calibrated screening model (screening_model.py): parameters, counterfactuals, numbers.tex
#   5. Figures
#   6. Check every number typed into the paper against the results
#   7. Compile Paper_Final.tex
#
# All results are written to output/paper_final/. Intermediate analysis files built from the
# person-level data are written to data/derived/ and are not part of the repository.

Sys.setenv(KMP_USE_SHM = '0', OMP_NUM_THREADS = '1')  # set before OpenMP loads; avoids a macOS crash
suppressPackageStartupMessages({
  library(data.table); library(fixest); library(deSolve); library(jsonlite); library(digest)
  library(ggplot2); library(cowplot)
})
setDTthreads(2); setFixest_nthreads(1)
started <- Sys.time()
step <- function(...) cat(format(Sys.time(), '%H:%M:%S'), '|', ..., '\n')

B <- 399L                                    # worker-bootstrap draws used throughout the paper
python <- Sys.getenv('PYTHON', unset = 'python3')
out <- 'output/paper_final'
for (d in c(out, file.path(out, 'figures'), file.path(out, 'model'), 'data/derived'))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)


# ============================================================================================
# 0. NLSY79 public-use release, 1979-2022 (U.S. Bureau of Labor Statistics)
# ============================================================================================
raw_dir <- 'data/raw/nlsy79/nlsy79_all_1979-2022'
raw_base <- file.path(raw_dir, 'nlsy79_all_1979-2022')
if (!all(file.exists(paste0(raw_base, c('.csv', '.cdb'))))) {
  zip <- 'data/raw/nlsy79/nlsy79_all_1979-2022.zip'
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(zip)) {
    step('Downloading the NLSY79 release (450 MB)')
    options(timeout = max(3600, getOption('timeout')))
    download.file('https://nlsinfo.org/cohort-data/nlsy79_all_1979-2022.zip', zip, mode = 'wb')
  }
  if (digest(file = zip, algo = 'sha256') != 'efb3bbd17ed602abf100be44802778ef88fad68aa80913cd07dce778ebda72d7')
    stop('The downloaded zip does not match the release used in the paper (SHA-256 differs).')
  step('Unzipping the CSV and codebook (about 7 GB)')
  unzip(zip, files = paste0('nlsy79_all_1979-2022', c('.csv', '.cdb')), exdir = raw_dir,
        unzip = if (nzchar(Sys.which('unzip'))) Sys.which('unzip') else 'internal')
}

# Variables are identified by question name and survey year in the codebook.
cb <- readLines(paste0(raw_base, '.cdb'), warn = FALSE)
h <- grep('^[A-Z][0-9]{5}\\.[0-9]{2} +\\[', cb)
meta <- data.table(code = gsub('\\.', '', substr(cb[h], 1, 9)),
                   qname = sub('^.*\\[([^]]+)\\].*$', '\\1', cb[h]),
                   survey = trimws(sub('^.*Survey Year:', '', cb[h])),
                   tier = trimws(cb[h + 1L]))
rm(cb, h)
ref <- function(q, y = NULL, required = TRUE) {
  ans <- meta[qname == q & (is.null(y) | survey %in% as.character(y)), code]
  if (length(ans) != 1L) {
    if (!required && length(ans) == 0L) return(NA_character_)
    stop('Ambiguous or absent codebook variable: ', q, ' / ', y)
  }
  ans
}
read_raw <- function(codes) fread(paste0(raw_base, '.csv'), select = unique(codes), showProgress = FALSE)
clean <- function(x) { x[x < 0] <- NA_real_; x }   # negative codes are NLSY missing-value codes
# Week w of the NLSY79 weekly arrays; a matrix of cumulative counts by person and week.
get_total <- function(mat, rows, weeks) {
  ans <- rep(NA_real_, length(rows))
  ok <- !is.na(weeks) & weeks >= 0 & weeks <= ncol(mat)
  ans[ok & weeks == 0] <- 0
  pos <- ok & weeks > 0
  ans[pos] <- mat[cbind(rows[pos], weeks[pos])]
  ans
}
# Broad occupation groups and sectors; 1970 Census codes before 2002, 2000 codes after.
occ_group <- function(x, year) {
  n <- ifelse(year >= 2004, x / 10, x)
  n[year < 2002 & n == 590] <- NA_real_
  fcase(year >= 2002 & n %in% c(20, 21), 'Farming',
        year < 2002 & between(n, 1, 245), 'Management/professional',
        year < 2002 & between(n, 260, 395), 'Sales/clerical',
        year < 2002 & between(n, 401, 785), 'Production/manual',
        year < 2002 & between(n, 801, 824), 'Farming',
        year < 2002 & between(n, 901, 984), 'Services',
        year >= 2002 & between(n, 1, 354), 'Management/professional',
        year >= 2002 & between(n, 360, 465), 'Services',
        year >= 2002 & between(n, 470, 593), 'Sales/clerical',
        year >= 2002 & between(n, 600, 613), 'Farming',
        year >= 2002 & between(n, 620, 975), 'Production/manual',
        default = NA_character_)
}
ind_group <- function(x, year) {
  n <- ifelse(year >= 2004, x / 10, x)
  fcase(year < 2002 & n == 107, 'Agriculture',
        year < 2002 & n %in% c(338, 339, 907), 'Transport/utilities/information',
        year < 2002 & between(n, 17, 28), 'Agriculture',
        year < 2002 & between(n, 47, 57), 'Mining',
        year < 2002 & between(n, 67, 77), 'Construction',
        year < 2002 & between(n, 107, 398), 'Manufacturing',
        year < 2002 & between(n, 407, 479), 'Transport/utilities/information',
        year < 2002 & between(n, 507, 698), 'Trade/food/lodging',
        year < 2002 & between(n, 707, 718), 'Finance/real estate',
        year < 2002 & n %in% c(777, 778), 'Trade/food/lodging',
        year < 2002 & between(n, 727, 897), 'Other services',
        year < 2002 & between(n, 907, 937), 'Public administration',
        year >= 2002 & between(n, 17, 29), 'Agriculture',
        year >= 2002 & between(n, 37, 49), 'Mining',
        year >= 2002 & between(n, 57, 69), 'Transport/utilities/information',
        year >= 2002 & n == 77, 'Construction',
        year >= 2002 & between(n, 107, 399), 'Manufacturing',
        year >= 2002 & between(n, 407, 579), 'Trade/food/lodging',
        year >= 2002 & between(n, 607, 678), 'Transport/utilities/information',
        year >= 2002 & between(n, 687, 719), 'Finance/real estate',
        year >= 2002 & between(n, 866, 869), 'Trade/food/lodging',
        year >= 2002 & between(n, 727, 929), 'Other services',
        year >= 2002 & between(n, 937, 959), 'Public administration',
        default = NA_character_)
}
# BLS CPI-U, U.S. city average, all items, NSA, annual averages (1982-84 = 100), from the
# January 2024 historical table. Wages are in 2018 dollars.
cpi <- data.table(year = 1994:2020, cpi = c(148.2, 152.4, 156.9, 160.5, 163.0, 166.6, 172.2, 177.1,
  179.9, 184.0, 188.9, 195.3, 201.6, 207.342, 215.303, 214.537, 218.056, 224.939, 229.594, 232.957,
  236.736, 237.017, 240.007, 245.120, 251.107, 255.657, 258.811))


# ============================================================================================
# 1. Analysis samples
# ============================================================================================

# ---- 1a. Weekly employment spells, 1994-2018, ages 25-55 -----------------------------------
# Spells come from the weekly labor-force status arrays, linked to longitudinal employer numbers.
# Events: EU (employment to nonemployment), EE (direct employer change), UE (job finding).
step('1a. Employment spells')
spells <- local({
  epoch <- as.Date('1977-12-31')
  years <- seq(1994L, 2018L, 2L)
  bcodes <- c(id = ref('CASEID', 1979), by = ref('Q1-3_A~Y', 1979), bm = ref('Q1-3_A~M', 1979))
  rmap <- rbindlist(lapply(years, function(y) data.table(year = y, month = ref('CURDATE~M', y), iyear = ref('CURDATE~Y', y))))
  jmap <- rbindlist(lapply(years, function(y) rbindlist(lapply(1:5, function(j)
    data.table(year = y, slot = j, wage = ref(paste0('HRP', j, '_WHRLY2'), y),
      cow = ref(paste0(if (y == 2006) 'COWALL-EMP_REVISED' else 'COWALL-EMP', sprintf('.%02d', j)), y),
      size = ref(paste0('QES-FIRMSZ2', sprintf('.%02d', j)), y))))))
  amap <- meta[grepl('^EMPLOYERS_ALL_NUM_ARRAY_[0-9]{4}\\.[0-9]{2}$', qname),
    .(year = as.integer(sub('.*_([0-9]{4})\\..*', '\\1', qname)), job = as.integer(sub('.*\\.', '', qname)), array = code)]
  # All survey-year array IDs are used for linking, including retrospective reports.
  amap[, slot := mapply(function(y, j) ref(sprintf('EMPLOYERS_ALL_ID_%d.%02d', y, j), required = FALSE), year, job)]
  amap[, stop := mapply(function(y, j) ref(sprintf('EMPLOYERS_ALL_STOPWEEK_%d.%02d', y, j), required = FALSE), year, job)]
  amap[, current := mapply(function(y, j) ref(sprintf('EMPLOYERS_ALL_CURWK_%d.%02d', y, j), required = FALSE), year, job)]
  amap[, reason := mapply(function(y, j) ref(sprintf('EMPLOYERS_ALL_WHYLEFT_%d.%02d', y, j), required = FALSE), year, job)]
  firstweek <- ceiling(as.numeric(as.Date('1994-01-01') - epoch) / 7)
  lastweek <- floor(as.numeric(as.Date('2018-12-31') - epoch) / 7)
  wmap <- meta[grepl('^STATUS_WK_NUM[0-9]+$', qname),
    .(code, week = as.integer(sub('STATUS_WK_NUM', '', qname)))][between(week, firstweek - 1, lastweek + 1)][order(week)]
  dmap <- meta[grepl('^JOB_WK_NUM[0-9]+_DUALJOB_NUM1$', qname),
    .(code, week = as.integer(sub('JOB_WK_NUM([0-9]+)_.*', '\\1', qname)))][week %in% wmap$week][order(week)]
  dmap2 <- meta[grepl('^JOB_WK_NUM[0-9]+_DUALJOB_NUM2$', qname),
    .(code, week = as.integer(sub('JOB_WK_NUM([0-9]+)_.*', '\\1', qname)))][week %in% wmap$week][order(week)]
  stopifnot(identical(wmap$week, dmap$week), identical(wmap$week, dmap2$week))
  need <- unique(na.omit(c(bcodes, unlist(rmap[, -1]), unlist(jmap[, -(1:2)]),
    unlist(amap[, -(1:2)]), wmap$code, dmap$code, dmap2$code)))
  wide <- read_raw(need)
  getcol <- function(code) if (is.na(code)) rep(NA_real_, nrow(wide)) else clean(wide[[code]])
  people <- as.data.table(lapply(bcodes, getcol)); people[by < 100, by := by + 1900]
  people[, row := .I]; stopifnot(!anyDuplicated(people$id))
  rounds <- rbindlist(lapply(1:nrow(rmap), function(k) { m <- rmap[k]
    data.table(id = people$id, year = m$year, month = getcol(m$month), iyear = getcol(m$iyear)) }))
  rounds[iyear < 100, iyear := iyear + 1900]
  rounds[, intdate := as.Date(sprintf('%04d-%02d-01', as.integer(iyear), as.integer(month)), format = '%Y-%m-%d')]
  rounds[, intweek := floor(as.numeric(intdate - epoch) / 7)]
  attrs <- rbindlist(lapply(1:nrow(jmap), function(k) { m <- jmap[k]
    data.table(id = people$id, year = m$year, slot = m$slot, wage = getcol(m$wage) / 100,
               cow = getcol(m$cow), size = getcol(m$size)) }))
  attrs[wage <= 0, wage := NA_real_]; attrs[size <= 0 | size == 99995, size := NA_real_]
  attrs <- merge(attrs, rounds[, .(id, year, intweek, intdate)], by = c('id', 'year'), all.x = TRUE)
  arr <- rbindlist(lapply(1:nrow(amap), function(k) { m <- amap[k]; a <- getcol(m$array); ii <- which(a > 100)
    data.table(id = people$id[ii], year = m$year, job = m$job, array = a[ii], slot = getcol(m$slot)[ii],
               stopweek = getcol(m$stop)[ii], current = getcol(m$current)[ii], reason = getcol(m$reason)[ii]) }))
  # Conflicting array-to-employer links cannot be assigned a job transition.
  conflicts <- arr[, .(jobs = uniqueN(job)), by = .(id, array)][jobs > 1]
  links <- unique(arr[, .(id, array, job)])[!conflicts, on = .(id, array)]
  stopifnot(!anyDuplicated(links[, .(id, array)]))
  records <- merge(arr[year %in% years], attrs, by = c('id', 'year', 'slot'), all.x = TRUE)
  # Current stop weeks must lie within the reported interview month.
  records[, monthlast := as.Date(format(intdate + 32, '%Y-%m-01')) - 1]
  records[, valid_stop := !is.na(stopweek) & !is.na(intweek) &
    fifelse(current == 1, stopweek >= intweek & stopweek <= floor(as.numeric(monthlast - epoch) / 7),
            stopweek <= ceiling(as.numeric(monthlast - epoch) / 7))]
  records[is.na(valid_stop) | !valid_stop, stopweek := NA_real_]
  records[, payweek := stopweek]
  records[, payyear := as.integer(format(epoch + 7 * payweek, '%Y'))]
  records[, real_wage := wage * cpi[year == 2018, cpi] / cpi$cpi[match(payyear, cpi$year)]]
  status <- as.matrix(wide[, wmap$code, with = FALSE]); dual <- as.matrix(wide[, dmap$code, with = FALSE])
  dual2 <- as.matrix(wide[, dmap2$code, with = FALSE]); rm(wide)
  lsplit <- split(links, by = 'id'); rsplit <- split(records, by = 'id')
  sp <- vector('list', nrow(people))
  for (i in seq_len(nrow(people))) {
    person <- people[i]; if (anyNA(person[, .(by, bm)])) next
    birthday <- as.Date(sprintf('%04d-%02d-15', as.integer(person$by), as.integer(person$bm)))
    age <- as.numeric(epoch + 7 * wmap$week - birthday) / 365.25
    eligible <- wmap$week >= firstweek & wmap$week <= lastweek & age >= 25 & age < 56
    x <- status[i, ]; lk <- lsplit[[as.character(person$id)]]; rr <- rsplit[[as.character(person$id)]]
    job <- if (is.null(lk)) rep(NA_integer_, length(x)) else lk$job[match(x, lk$array)]
    baddual <- is.na(dual[i, ]) | !dual[i, ] %in% c(0, -4)
    # Positive: longitudinal employer, -4: unemployment; other states are censoring boundaries.
    state <- ifelse(x == 4, -4L, ifelse(x > 100 & !is.na(job), job, -999L))
    # Resolve only isolated one-week overlaps between two known employers, with different sole
    # jobs immediately before and after and no third concurrent job; the week goes to the origin.
    resolved <- rep(FALSE, length(x))
    for (t in which(baddual & !is.na(dual[i, ]) & dual[i, ] > 100)) {
      if (t <= 1 || t >= length(x) || baddual[t - 1] || baddual[t + 1]) next
      a <- state[t - 1]; b <- state[t + 1]; dj <- lk$job[match(dual[i, t], lk$array)]
      if (a > 0 && b > 0 && a != b && !is.na(dj) && dual2[i, t] %in% c(0, -4) &&
          setequal(c(state[t], dj), c(a, b))) { state[t] <- a; resolved[t] <- TRUE }
    }
    state[(baddual & !resolved) | !eligible] <- -999L
    runs <- rle(state); ends <- cumsum(runs$lengths); begins <- ends - runs$lengths + 1L
    d <- data.table(id = person$id, job = runs$values, startweek = wmap$week[begins], endweek = wmap$week[ends])
    d[, `:=`(prev_job = shift(job), next_job = shift(job, type = 'lead'), episode = .I)]
    d <- d[job != -999]
    if (!nrow(d)) next
    d[, `:=`(size = NA_real_, cow = NA_real_, reason = NA_real_)]
    if (!is.null(rr)) for (j in which(d$job > 0)) {
      candidates <- rr[job == d$job[j] & !is.na(payweek) & payweek >= d$startweek[j] - 1 & payweek <= d$endweek[j] + 1]
      if (nrow(candidates)) {
        setorder(candidates, payweek, year)
        # Size and class of worker come from the first dated report for the spell.
        z <- candidates[!is.na(real_wage) & cow %in% 1:5][1]
        if (nrow(z) && !is.na(z$id)) d[j, `:=`(size = z$size, cow = z$cow)]
        else d[j, cow := candidates[!is.na(cow), cow][1]]
      }
      exits <- rr[job == d$job[j] & current == 0 & !is.na(stopweek) & abs(stopweek - d$endweek[j]) <= 2]
      if (nrow(exits)) { exits[, distance := abs(stopweek - d$endweek[j])]; setorder(exits, distance, year); d[j, reason := exits$reason[1]] }
    }
    d[, `:=`(weeks = endweek - startweek + 1, private = cow %in% c(2, 3))]
    # Adjacent means adjacent in the full weekly history, not after dropping missing data.
    d[, `:=`(next_episode = shift(episode, type = 'lead'))]
    d[, state := ifelse(job == -4, 'U', 'E')]
    # Keep private-sector employment spells and every observed nonemployment spell;
    # transitions to work outside the private sector censor.
    d[, included := state == 'U' | private]
    d[, next_included := shift(included, type = 'lead')]
    d[next_episode != episode + 1 | is.na(next_episode), next_included := FALSE]
    d[, event := fcase(included & next_included & state == 'E' & next_job == -4, 'EU',
      included & next_included & state == 'E' & next_job > 0 & next_job != job, 'EE',
      included & next_included & state == 'U' & next_job > 0, 'UE', default = 'Censored')]
    sp[[i]] <- d
  }
  spells <- rbindlist(sp, fill = TRUE); rm(sp, status, dual, dual2, lsplit, rsplit)
  spells <- spells[included == TRUE]
  setorder(spells, id, startweek)
  spells[, block := cumsum(is.na(shift(endweek)) | startweek != shift(endweek) + 1L | shift(event, fill = 'Censored') == 'Censored'), by = id]
  # 80/20 worker split: the training workers give the flow targets of the two-type benchmarks.
  spells[, split := 'Training']
  set.seed(19981979L); ids <- sort(unique(spells$id)); test_ids <- sample(ids, ceiling(.2 * length(ids)))
  spells[id %in% test_ids, split := 'Validation']
  spells[, spell_id := .I]
  spells <- spells[, .(spell_id, id, job, block, state, startweek, endweek, weeks, size, reason, event, split)]
  # Every event has its destination in the same consecutive block.
  stopifnot(spells[, all(event == 'Censored' | (!is.na(shift(state, type = 'lead')) &
    shift(id, type = 'lead') == id & shift(block, type = 'lead') == block))])
  stopifnot(!anyDuplicated(spells[, .(id, startweek)]), all(spells$weeks > 0))
  spells
})
saveRDS(spells, 'data/derived/spells.rds')

# ---- 1b. Worker panel, AFQT and early earnings capacity ----------------------------------
# Interview-dated main jobs 1994-2018 (ages 25-55, private employees), with workplace size,
# real hourly wages and a 1988-93 earnings-capacity index. Also keeps the raw extract that later
# steps use (interview states, employer start dates, weekly status).
step('1b. Worker panel')
nlsy <- local({
  years <- seq(1994L, 2018L, 2L)
  # Wage and size are observed for round-specific job slots 1-5.
  job_map <- rbindlist(lapply(years, function(y) rbindlist(lapply(1:5, function(j) {
    suffix <- sprintf('.%02d', j)
    data.table(year = y, slot = j,
      wage = ref(paste0('HRP', j, '_WHRLY2'), y),
      size = ref(paste0('QES-FIRMSZ2', suffix), y),
      cow = ref(paste0(if (y == 2006) 'COWALL-EMP_REVISED' else 'COWALL-EMP', suffix), y),
      occupation = ref(paste0('OCCALL-EMP', suffix), y),
      industry = ref(paste0('INDALL-EMP', suffix), y),
      tenure = ref(paste0('TENURE', j), y),
      current = ref(paste0('QES-23', suffix), y))
  }))))
  round_map <- rbindlist(lapply(c(years, 2020L, 2022L), function(y) data.table(year = y,
    age = ref('AGEATINT', y), month = ref('CURDATE~M', y), intyear = ref('CURDATE~Y', y))))
  # EHR job positions are longitudinal within respondent; round IDs are not.
  ehr_map <- meta[grepl('^EMPLOYERS_ALL_ID_[0-9]{4}\\.[0-9]{2}$', qname)]
  ehr_map[, `:=`(year = as.integer(sub('.*_([0-9]{4})\\..*', '\\1', qname)), job = as.integer(sub('.*\\.', '', qname)))]
  ehr_map <- ehr_map[year %in% years]
  spells_map <- rbindlist(lapply(1:67, function(j) {
    suf <- sprintf('.%02d', j)
    data.table(job = j,
      uid = ref(paste0('EMPLOYERS_ALL_UID', suf)),
      sm = ref(paste0('EMPLOYERS_ALL_STARTDATE_ORIGINAL', suf, '~M')),
      sy = ref(paste0('EMPLOYERS_ALL_STARTDATE_ORIGINAL', suf, '~Y')),
      em = ref(paste0('EMPLOYERS_ALL_STOPDATE_MOST_RECENT', suf, '~M')),
      ey = ref(paste0('EMPLOYERS_ALL_STOPDATE_MOST_RECENT', suf, '~Y')))
  }))
  week_map <- meta[grepl('^STATUS_WK_NUM[0-9]+$', qname)]
  week_map[, week := as.integer(sub('STATUS_WK_NUM', '', qname))]
  week_map <- week_map[week > 0][order(week)]
  stopifnot(identical(week_map$week, seq_len(nrow(week_map))))
  base_codes <- c(id = ref('CASEID', 1979), education = ref('HGCREV94', 1994),
                  ever = ref('HGC_EVER'), birth_year = ref('Q1-3_A~Y', 1979),
                  birth_month = ref('Q1-3_A~M', 1979),
                  sex = ref('SAMPLE_SEX', 1979), race = ref('SAMPLE_RACE'))
  employed_codes <- vapply(years, function(y) ref('DOI_EMPLOYED', y), '')   # for Step 2c
  # Round-specific exits preserve departures followed by returns to the same employer.
  stability_map <- meta[grepl('^EMPLOYERS_ALL_CURWK_[0-9]{4}\\.[0-9]{2}$', qname),
    .(year = as.integer(sub('.*_([0-9]{4})\\..*', '\\1', qname)), job = as.integer(sub('.*\\.', '', qname)), current = code)]
  stability_map <- stability_map[year <= 2022]
  stability_map[, stopweek := mapply(function(y, j)
    ref(paste0('EMPLOYERS_ALL_STOPWEEK_', y, '.', sprintf('%02d', j)), required = FALSE), year, job)]
  stability_codes <- na.omit(unique(unlist(stability_map[, -(1:2)])))
  needed <- unique(c(base_codes, unlist(job_map[, -(1:2)]), unlist(round_map[, -1]), ehr_map$code,
                     unlist(spells_map[, -1]), week_map$code, employed_codes, stability_codes))
  stopifnot(!anyNA(needed))
  wide <- read_raw(needed)
  stopifnot(!anyDuplicated(wide[[base_codes['id']]]))
  base <- as.data.table(lapply(base_codes, function(c) clean(wide[[c]])))
  base[birth_year < 100, birth_year := birth_year + 1900]
  base[, stable_school := !is.na(education) & education <= 20 & education == ever]
  base[, row := .I]
  rounds <- rbindlist(lapply(seq_len(nrow(round_map)), function(k) {
    m <- round_map[k]
    data.table(id = base$id, year = m$year, age = clean(wide[[m$age]]),
               im = clean(wide[[m$month]]), iy = clean(wide[[m$intyear]]))
  }))
  rounds[iy < 100, iy := iy + 1900]
  rounds[, intmonth := iy * 12 + im - 1]
  rounds <- merge(rounds[, .(id, year, age, intmonth)], base, by = 'id', sort = FALSE)
  jobs <- rbindlist(lapply(seq_len(nrow(job_map)), function(k) {
    m <- job_map[k]
    z <- as.data.table(lapply(m[, -(1:2)], function(c) clean(wide[[c]])))
    z[, `:=`(id = base$id, year = m$year, slot = m$slot)]
    z
  }))
  jobs <- merge(jobs, rounds, by = c('id', 'year'), sort = FALSE)
  jobs[, `:=`(wage = wage / 100, tenure = tenure / 52)]
  jobs[size == 99995 | size <= 0, size := NA_real_]
  jobs[wage <= 0, wage := NA_real_]
  link <- rbindlist(lapply(seq_len(nrow(ehr_map)), function(k) {
    m <- ehr_map[k]; z <- wide[[m$code]]; take <- which(z > 0)
    data.table(id = base$id[take], year = m$year, job = m$job, slot = z[take])
  }))
  stopifnot(!anyDuplicated(link[, .(id, year, slot)]), !anyDuplicated(link[, .(id, year, job)]))
  jobs <- merge(jobs, link, by = c('id', 'year', 'slot'), all.x = TRUE, sort = FALSE)
  emp <- rbindlist(lapply(seq_len(nrow(spells_map)), function(k) {
    m <- spells_map[k]
    z <- as.data.table(lapply(m[, -1], function(c) clean(wide[[c]])))
    z[, `:=`(id = base$id, job = m$job)]
    z[!is.na(uid)]
  }))
  emp[sy < 100, sy := sy + 1900]
  emp[ey < 100, ey := ey + 1900]
  emp[, `:=`(start = fifelse(sm %in% 1:12, sy * 12 + sm - 1, NA_real_), end = fifelse(em %in% 1:12, ey * 12 + em - 1, NA_real_))]
  emp <- emp[, .(id, job, uid, start, end)]
  stopifnot(!anyDuplicated(emp[, .(id, job)]))
  jobs <- merge(jobs, emp, by = c('id', 'job'), all.x = TRUE, sort = FALSE)
  # Current pay refers to the interview; former-job pay refers to its latest end.
  jobs[, paymonth := fifelse(current == 1, intmonth, pmin(end, intmonth))]
  jobs[, paydate := as.Date(NA)]
  jobs[!is.na(paymonth), paydate := as.Date(sprintf('%04d-%02d-15', as.integer(paymonth %/% 12), as.integer(paymonth %% 12 + 1)))]
  jobs[, payage := fifelse(current == 1, age, floor((paymonth - (birth_year * 12 + birth_month - 1)) / 12))]
  jobs[, `:=`(occ = occ_group(occupation, year), ind = ind_group(industry, year))]
  stability_history <- rbindlist(lapply(seq_len(nrow(stability_map)), function(k) {
    m <- stability_map[k]
    data.table(id = base$id, year = m$year, job = m$job, current = clean(wide[[m$current]]),
               stopweek = if (is.na(m$stopweek)) NA_real_ else clean(wide[[m$stopweek]]))
  }))[!is.na(current)]
  status <- as.matrix(wide[, week_map$code, with = FALSE])   # weekly labor-force status, week 1 = Jan 1978

  # AFQT (standardized on the training workers) and the 1988-93 earnings-capacity index Q.
  fixed_map <- c(afqt = ref('AFQT-3', 1981), mother = ref('HGC-MOTHER', 1979), father = ref('HGC-FATHER', 1979),
                 rotter = ref('ROTTER_SCORE', 1979), esteem = ref('ROSENBERG_ESTEEM_SCORE', 1980))
  extra_map <- rbindlist(lapply(years, function(y) data.table(year = y, region = ref('REGION', y),
    weight = ref('SAMPWEIGHT', y), hours = ref('HOURS_WORKED_WEEK_ALL.01', y))))
  early_map <- rbindlist(lapply(1988:1993, function(y) data.table(year = y, wage = ref('HRP1_WHRLY2', y),
    age = ref('AGEATINT', y), current = ref('QES-23.01', y), cow = ref('COWALL-EMP.01', y),
    cpscow = ref('CPS-QES-56C', y), samecps = ref('QES-52.01', y), tenure = ref('TENURE1', y),
    month = ref('CURDATE~M', y), iyear = ref('CURDATE~Y', y, required = FALSE))))
  extra_need <- unique(na.omit(c(base_codes['id'], fixed_map, unlist(extra_map[, -1]), unlist(early_map[, -1]))))
  ew <- read_raw(extra_need)
  stopifnot(all(ew[[base_codes['id']]] == base$id))
  getextra <- function(code) if (is.na(code)) rep(NA_real_, nrow(base)) else clean(ew[[code]])
  people <- cbind(base[, .(id, row, education, sex, race, birth_year, birth_month)], as.data.table(lapply(fixed_map, getextra)))
  people[!between(education, 0, 20), education := NA_real_]
  people[mother > 20, mother := NA_real_]; people[father > 20, father := NA_real_]
  # Fixed 80/20 worker split; standardizations use training workers only.
  set.seed(791025L); test_ids <- sample(sort(people$id), ceiling(nrow(people) * .2)); people[, holdout := id %in% test_ids]
  scale_train <- function(x) { mu <- mean(x[!people$holdout], na.rm = TRUE); ss <- sd(x[!people$holdout], na.rm = TRUE); (x - mu) / ss }
  people[, A := scale_train(afqt)]
  pc_vars <- c('education', 'afqt', 'mother', 'father', 'rotter', 'esteem')
  pc_ok <- complete.cases(people[, ..pc_vars]); pc_train <- pc_ok & !people$holdout
  pc <- prcomp(people[pc_train, ..pc_vars], center = TRUE, scale. = TRUE)
  orient <- sign(pc$rotation['education', 1]); people[, P := NA_real_]
  people[pc_ok, P := as.numeric(predict(pc, newdata = people[pc_ok, ..pc_vars])[, 1]) * orient / pc$sdev[1]]
  early <- rbindlist(lapply(seq_len(nrow(early_map)), function(k) { m <- early_map[k]
    data.table(id = base$id, row = base$row, earlyyear = m$year, wage = getextra(m$wage) / 100, age = getextra(m$age),
      current = getextra(m$current), cow = getextra(m$cow), cpscow = getextra(m$cpscow), samecps = getextra(m$samecps),
      tenure = getextra(m$tenure) / 52, month = getextra(m$month),
      iyear = if (is.na(m$iyear)) rep(m$year, nrow(base)) else getextra(m$iyear)) }))
  early[, cow := fifelse(samecps == 1, cpscow, fifelse(samecps == 0, cow, NA_real_))]
  early[iyear < 100, iyear := iyear + 1900]
  early[, earlyyear := iyear]
  early[, date := as.Date(sprintf('%04d-%02d-01', as.integer(iyear), as.integer(month)), format = '%Y-%m-%d')]
  early <- merge(early, people[, .(id, holdout)], by = 'id')[wage > 0 & age >= 18 & current == 1 & cow %in% c(1, 2) & !is.na(date) & date < as.Date('1994-01-01')]
  epoch <- as.Date('1977-12-31')
  early_end <- floor(as.numeric(early$date - epoch) / 7) - 1L
  start18 <- pmax(1L, floor(as.numeric(as.Date(sprintf('%04d-%02d-15', as.integer(base$birth_year + 18), as.integer(base$birth_month))) - epoch) / 7))
  # Actual experience counts work weeks since age 18; unknown labor states censor it.
  cwork <- t(apply(status >= 100, 1, cumsum))
  knownmat <- matrix(status %in% c(2, 4, 5, 7), nrow(status)) | status >= 100
  cunknown <- t(apply(!knownmat, 1, cumsum))
  early[, experience := (get_total(cwork, row, early_end) - get_total(cwork, row, start18[row] - 1L)) / 52]
  early[get_total(cunknown, row, early_end) - get_total(cunknown, row, start18[row] - 1L) > 0, experience := NA_real_]
  early <- early[complete.cases(experience, tenure) & experience >= 0 & tenure >= 0]
  stopifnot(nrow(early) > 1000L, uniqueN(early$id) > 1000L)
  early[, `:=`(lw = log(wage), experience2 = experience^2)]
  efit <- feols(lw ~ experience + experience2 + tenure | id + earlyyear, data = early[holdout == FALSE], notes = FALSE)
  early_adjust <- function(m, d) { b <- coef(m); d$lw - drop(as.matrix(d[, names(b), with = FALSE]) %*% b) - fixef(m)$earlyyear[as.character(d$earlyyear)] }
  sigma2 <- sum(resid(efit)^2) / (nobs(efit) - efit$nparams)
  early[, adjusted := early_adjust(efit, early)]
  earnings_type <- early[, .(raw = mean(adjusted), n = .N), by = .(id, holdout)]
  mu_alpha <- mean(earnings_type[holdout == FALSE, raw])
  tau2 <- max(0, var(earnings_type[holdout == FALSE, raw]) - mean(sigma2 / earnings_type[holdout == FALSE, n]))
  earnings_type[, reliability := tau2 / (tau2 + sigma2 / n)]
  earnings_type[, alpha := mu_alpha + reliability * (raw - mu_alpha)]
  alpha_mu <- earnings_type[holdout == FALSE, mean(alpha)]; alpha_sd <- earnings_type[holdout == FALSE, sd(alpha)]
  earnings_type[, Q := (alpha - alpha_mu) / alpha_sd]
  people <- merge(people, earnings_type[, .(id, Q, n, reliability)], by = 'id', all.x = TRUE, sort = FALSE)
  people[n < 2, Q := NA_real_]
  extra_rounds <- rbindlist(lapply(seq_len(nrow(extra_map)), function(k) { m <- extra_map[k]
    data.table(id = base$id, year = m$year, region = getextra(m$region), weight = getextra(m$weight) / 100, hours = getextra(m$hours)) }))
  rm(ew)
  # Exact employer stop week of current reports dates each measurement.
  bounds <- unique(rounds[, .(id, year, intmonth)])
  bounds[, first := as.Date(sprintf('%04d-%02d-01', as.integer(intmonth %/% 12), as.integer(intmonth %% 12 + 1)), format = '%Y-%m-%d')]
  bounds[, last := as.Date(format(first + 32, '%Y-%m-01')) - 1]
  sh <- merge(stability_history, bounds, by = c('id', 'year'), all.x = TRUE)
  sh <- sh[!is.na(stopweek) & !is.na(first) & fifelse(current == 1,
    between(stopweek, floor(as.numeric(first - epoch) / 7), ceiling(as.numeric(last - epoch) / 7)),
    stopweek <= ceiling(as.numeric(last - epoch) / 7))]
  j <- merge(jobs, sh[, .(id, year, job, week = stopweek, record_current = current)], by = c('id', 'year', 'job'))
  j <- j[cow %in% c(1, 2, 3) & size > 0 & !is.na(week)]
  j <- merge(j, extra_rounds, by = c('id', 'year'), all.x = TRUE)
  j <- merge(j, people[, .(id, A, P, Q, n, reliability, holdout)], by = 'id', all.x = TRUE)
  j[, calendar := as.integer(fifelse(current == 1, intmonth %/% 12, as.numeric(format(epoch + 7 * week, '%Y'))))]
  j[, `:=`(E = education - 12, logs = log(size), logw = log(wage * 251.107 / cpi$cpi[match(calendar, cpi$year)]), large = as.integer(size >= 100))]
  # Main current-job observations only; no interpolation of wages or size.
  p <- j[slot == 1 & current == 1 & record_current == 1 & cow %in% c(2, 3) & between(payage, 25, 55) & !is.na(E) & !is.na(logs)]
  p[, age := payage]; p[, landmark := .I]
  stopifnot(!anyDuplicated(p[, .(id, year)]))
  p[, experience := (get_total(cwork, row, week - 1) - get_total(cwork, row, start18[row] - 1)) / 52]
  p[get_total(cunknown, row, week - 1) - get_total(cunknown, row, start18[row] - 1) > 0, experience := NA_real_]
  p <- p[, .(id, row, year, calendar, job, week, landmark, education, E, A, P, Q, size, large, logs, logw, age, sex, race,
             region, experience, tenure, hours, occ, ind, weight, holdout)]
  list(panel = p, people = people[, .(id, A, sex, race)], ids = base$id, wide = wide, status = status)
})
saveRDS(nlsy$panel, 'data/derived/panel.rds')

# ---- 1c. Earnings-capacity panel, 1988-2000 ------------------------------------------------
# Wage histories with linked employer identities: 1988-93 histories give each worker's persistent
# earnings capacity (FE2 worker effect); 1994-2000 observations are the later outcomes.
step('1c. Earnings-capacity panel')
we <- local({
  ids <- nlsy$ids; p <- nlsy$panel; people <- nlsy$people
  wfy <- c(1988:1994, 1996, 1998, 2000)
  wref <- function(q, y) { co <- meta[qname == q & survey == as.character(y), code]
    if (!length(co) && q == 'CURDATE~Y') return(NA_character_)
    if (length(co) != 1) stop(paste('Ambiguous/missing variable', q, y)); co }
  wmap <- rbindlist(lapply(wfy, function(y) data.table(year = y,
    wage = wref('HRP1_WHRLY2', y), current = wref('QES-23.01', y),
    size = wref(if (y < 1994) 'CPS-QES-FIRMSZ2' else 'QES-FIRMSZ2.01', y),
    cow = wref(if (y < 1994) 'CPS-QES-56C' else 'COWALL-EMP.01', y),
    occ = wref(if (y < 1994) 'CPSOCC70' else 'OCCALL-EMP.01', y),
    ind = wref(if (y < 1994) 'CPSIND70' else 'INDALL-EMP.01', y),
    age = wref('AGEATINT', y), edu = wref(sprintf('HGCREV%02d', y %% 100), y), region = wref('REGION', y),
    month = wref('CURDATE~M', y), calendar = wref('CURDATE~Y', y))))
  wlinks <- meta[grepl('^EMPLOYERS_ALL_(ID|CPSJOB)_[0-9]{4}\\.[0-9]{2}$', qname)]
  wlinks[, `:=`(year = as.integer(sub('.*_([0-9]{4})\\..*', '\\1', qname)), job = as.integer(sub('.*\\.', '', qname)),
                kind = sub('^EMPLOYERS_ALL_([^_]+)_.*', '\\1', qname))]
  wlinks <- wlinks[year %in% wfy & (kind == 'ID' | year < 1994)]
  ww <- read_raw(na.omit(unique(c(unlist(wmap[, -1]), wlinks$code))))
  stopifnot(nrow(ww) == length(ids))
  wl <- rbindlist(lapply(seq_len(nrow(wlinks)), function(k) { m <- wlinks[k]; ix <- which(ww[[m$code]] == 1)
    data.table(id = ids[ix], year = m$year, job = m$job, kind = m$kind) }))
  wl <- wl[, if (.N == 1) .SD, by = .(id, year, kind)]
  wf <- rbindlist(lapply(seq_len(nrow(wmap)), function(k) { m <- wmap[k]
    z <- as.data.table(lapply(m[, -1], function(co) if (is.na(co)) rep(m$year, length(ids)) else clean(ww[[co]])))
    z[, `:=`(id = ids, row = seq_along(ids), year = m$year)]; z }))
  rm(ww)
  wf[calendar < 100, calendar := calendar + 1900]
  wf <- merge(wf, wl[kind == 'ID', .(id, year, job)], by = c('id', 'year'), all.x = TRUE)
  wf <- merge(wf, wl[kind == 'CPSJOB', .(id, year, cpsjob = job)], by = c('id', 'year'), all.x = TRUE)
  # All 1988-93 employers with a positive current wage, before requiring complete controls.
  wsource <- wf[year < 1994 & calendar < 1994 & current == 1 & wage > 0 & age >= 18]
  wbad <- wsource[is.na(job), unique(id)]; wsource <- unique(wsource[!is.na(job), .(id, job)])
  wf <- wf[current == 1 & wage > 0 & age >= 18 & between(month, 1, 12) & between(calendar, 1988, 2000) & !is.na(job)]
  # Before 1994, CPS size, industry and occupation are used only when the CPS job is the wage job.
  wf <- wf[year >= 1994 | job == cpsjob]
  wf <- wf[(year < 1994 & cow %in% 1:2) | (year >= 1994 & cow %in% 1:3)]
  wf <- wf[!id %in% wbad]
  wf[, lw := log(wage / 100)]; wf[size <= 0 | size == 99995, size := NA_real_]
  wf[, `:=`(occ = occ_group(occ, year), ind = ind_group(ind, year), logs = log(size), large = as.integer(size >= 100))]
  # Experience strictly before the interview month, from the weekly work histories.
  wb <- nlsy$wide
  wby <- clean(wb[[wref('Q1-3_A~Y', 1979)]]); wby[wby < 100] <- wby[wby < 100] + 1900
  wbm <- clean(wb[[wref('Q1-3_A~M', 1979)]])
  wstart <- pmax(1L, floor(as.numeric(as.Date(sprintf('%04d-%02d-15', as.integer(wby + 18), as.integer(wbm))) - as.Date('1978-01-01')) / 7) + 1L)
  wf[, endweek := floor(as.numeric(as.Date(sprintf('%04d-%02d-01', as.integer(calendar), as.integer(month))) - as.Date('1978-01-01')) / 7)]
  ws <- nlsy$status; wf[, experience := NA_real_]
  for (rr in unique(wf$row)) { ix <- which(wf$row == rr); v <- ws[rr, ]; cw <- c(0, cumsum(v >= 100))
    cu <- c(0, cumsum(!(v %in% c(2, 4, 5, 7) | v >= 100))); en <- wf$endweek[ix]; st <- wstart[rr] - 1L
    ok <- !is.na(en) & en >= st & en <= length(v); ii <- ix[ok]; ee <- en[ok]; known <- cu[ee + 1] - cu[st + 1] == 0
    wf[ii[known], experience := (cw[ee[known] + 1] - cw[st + 1]) / 52] }
  wf[, experience2 := experience^2]
  wf <- merge(wf, people[, .(id, A, sex, race)], by = 'id', all.x = TRUE)
  oldQ <- unique(p[is.finite(Q), .(id, Q)]); stopifnot(!anyDuplicated(oldQ$id))
  wf <- merge(wf, oldQ, by = 'id', all.x = TRUE)
  wf <- wf[complete.cases(lw, experience, occ, ind, region, logs, calendar, edu) & between(edu, 0, 20)]
  wf <- wf[, .(id, year, calendar, month, job, lw, experience, experience2, occ, ind, region, size, logs, large, edu, age, A, sex, race, Q)]
  setorder(wf, id, calendar, month, year); stopifnot(!anyDuplicated(wf[, .(id, year)]))
  # 1988-93 histories with at least three reports in three different years.
  wpreall <- wf[year < 1994 & calendar < 1994]
  wcoverage <- wpreall[, .(Reports = .N, Employers = uniqueN(job), Years = uniqueN(calendar)), by = id]
  wpre <- wpreall[id %in% wcoverage[Reports >= 3 & Years >= 3, id]]
  wanchor <- wpre[, .SD[.N], by = id][, .(id, initiallogs = logs, initiallarge = large, initialyear = calendar,
                                          initialage = age, initialedu = edu, initialregion = region)]
  wpost <- merge(wf[year >= 1994 & between(calendar, 1994, 2000)], wanchor, by = 'id')
  wpost[, gap := calendar - initialyear]
  wsource[, source := TRUE]; wpost <- merge(wpost, wsource, by = c('id', 'job'), all.x = TRUE)
  wpost[, new := is.na(source)]; wpost[, source := NULL]
  wpost <- wpost[complete.cases(A, sex, race, initialedu, initialage, initialregion)]
  setorder(wpost, id, calendar, month, year)
  # First genuinely new employer, 1994-2000.
  wnew <- wpost[new == TRUE][, .SD[1], by = id]
  stopifnot(!anyDuplicated(wnew$id), nrow(merge(wnew[, .(id, job)], wsource, by = c('id', 'job'))) == 0,
            max(wpre$calendar) < min(wpost$calendar))
  list(pre = wpre, post = wpost, new = wnew)
})
saveRDS(we, 'data/derived/earnings_capacity.rds')

# ---- 1d. Flow-model sample, 1994-2000 ------------------------------------------------------
# Persistent earnings capacity, its quintiles, the later wage panel linked to employment spells,
# first new employers, and spells through 2000.
step('1d. Flow sample')
pre <- copy(we$pre)
# Persistent earnings capacity: FE2 worker effect on 1988-93 wages, shrunk by its reliability and
# standardized. mult holds bootstrap multiplicities (all ones for the point estimate).
scorefit <- function(mult = NULL) {
  if (is.null(mult)) mult <- data.table(id = unique(pre$id), mult = 1)
  z <- merge(pre, mult, by = 'id')[mult > 0]
  f <- feols(lw ~ experience + experience2 + factor(occ) + factor(ind) + factor(region) | id + calendar, z, weights = ~mult, notes = FALSE, warn = FALSE)
  a <- fixef(f)$id; t <- z[, .(Reports = .N, mult = mult[1]), by = id]; t[, raw := unname(a[as.character(id)])]; t[, raw := raw - weighted.mean(raw, mult)]
  sig <- sum(z$mult * resid(f)^2) / (sum(z$mult) - sum(t$mult) - (f$nparams - nrow(t)))
  tau <- max(0, weighted.mean(t$raw^2, t$mult) - weighted.mean(sig / t$Reports, t$mult))
  t[, score := tau / (tau + sig / Reports) * raw]
  t[, score := (score - weighted.mean(score, mult)) / sqrt(weighted.mean((score - weighted.mean(score, mult))^2, mult))]
  t[, .(id, score, mult)]
}
wq <- function(x, w, p) { o <- order(x); approx(cumsum(w[o]) / sum(w), x[o], xout = p, rule = 2)$y }
wvar <- function(x, w) weighted.mean((x - weighted.mean(x, w))^2, w)
controls <- 'A+initialedu+initialage+I(initialage^2)+factor(sex)+factor(race)+factor(initialregion)+experience+experience2+factor(calendar)+initiallogs'
controls_noA <- sub('^A\\+', '', controls)
formula_for <- function(y, extra = '') as.formula(paste(y, '~score+', controls, extra))
reg <- function(y, z, extra = '') feols(formula_for(y, extra), z, weights = ~wt, vcov = ~id, notes = FALSE, warn = FALSE)
flow_rate <- function(z, ev) { m <- if ('mult' %in% names(z)) z$mult else rep(1, nrow(z)); st <- if (ev == 'UE') 'U' else 'E'
  sum(m * (z$event == ev)) / sum(m[z$state == st] * z$weeks[z$state == st] / 52) }

types <- scorefit(); bounds <- quantile(types$score, c(.2, .4, .6, .8)); types[, g := findInterval(score, bounds, left.open = TRUE) + 1L]
support <- types[, .(z = mean(score)), by = g][order(g)]; support[, aunit := (z - min(z)) / (max(z) - min(z))]
fs <- local({
  sp <- spells
  d <- merge(copy(we$post), types[, .(id, score, g)], by = 'id')
  epoch <- as.Date('1977-12-31'); d[, obs := .I]; d[, firstdate := as.Date(sprintf('%04d-%02d-01', calendar, month))]
  d[, lastdate := as.Date(format(firstdate + 32, '%Y-%m-01')) - 1]
  d[, `:=`(lo = floor(as.numeric(firstdate - epoch) / 7), hi = ceiling(as.numeric(lastdate - epoch) / 7))]
  # Keep wage observations that fall inside an employment spell at the same employer.
  links <- merge(d[, .(id, job, obs, lo, hi)], sp[state == 'E', .(id, job, startweek, endweek)], by = c('id', 'job'), allow.cartesian = TRUE)
  d <- d[obs %in% unique(links[startweek <= hi & endweek >= lo, obs])]; setorder(d, id, calendar, month)
  anchor <- pre[order(calendar, month), .SD[.N], by = id][, .(id, t0 = calendar + month / 12)]
  d <- merge(d, anchor, by = 'id'); setorder(d, id, calendar, month)
  d[, time := calendar + month / 12]; d[, horizon := time - t0]; d[, previous := shift(time, fill = t0[1]), by = id]
  d[, newhorizon := time - previous]; stopifnot(all(d$horizon > 0), all(d$newhorizon > 0))
  d[, real_lw := lw + log(251.107 / cpi$cpi[match(calendar, cpi$year)])]
  d[, wt := 1 / .N, by = id]
  # Rank-initialize from 1988-93 workplace size, never a later size outcome.
  people <- unique(d[, .(id, g, score, initiallogs)]); setorder(people, id)
  people[, v0 := (frank(initiallogs, ties.method = 'average') - .5) / .N]
  d <- merge(d, people[, .(id, v0)], by = 'id'); setorder(d, id, calendar, month)
  n <- d[new == TRUE, .SD[1], by = id]; n[, wt := 1]
  sf <- copy(sp[id %in% people$id]); last <- floor(as.numeric(as.Date('2000-12-31') - epoch) / 7)
  sf <- sf[startweek <= last]; sf[endweek > last, `:=`(endweek = last, event = 'Censored')]; sf[, weeks := endweek - startweek + 1]
  sf <- merge(sf, people[, .(id, g, score)], by = 'id')
  pairs <- copy(d); pairs[, `:=`(priorw = shift(real_lw), priorjob = shift(job), priorlogs = shift(logs), priorcal = shift(time)), by = id]
  pairs <- pairs[between(time - priorcal, 1.5, 2.5) & job != priorjob]; pairs[, wt := 1 / .N, by = id]
  list(d = d, n = n, sf = sf, people = people, pairs = pairs)
})
# Data moments of the flow sample (Table 3 and the offer-access benchmark).
empirical <- function(dd, nn, ss, s = support) {
  out <- c(UE = flow_rate(ss, 'UE'), EE = flow_rate(ss, 'EE'), EU = flow_rate(ss, 'EU'),
    Portability = coef(reg('real_lw', nn))['score'], Sorting = coef(reg('large', dd))['score'],
    Destination = coef(reg('logs', nn))['score'], SizeSD = sqrt(wvar(dd$logs, dd$wt)),
    Median = wq(exp(dd$real_lw), dd$wt, .5), LargeShare = weighted.mean(dd$large, dd$wt))
  fw <- reg('real_lw', dd); out <- c(out, WageSD = sqrt(wvar(resid(fw) + coef(fw)['score'] * dd$score, dd$wt)))
  ss <- copy(ss); if (!'mult' %in% names(ss)) ss[, mult := 1]
  rr <- ss[state == 'E', .(r = sum(mult * (event == 'EE')) / sum(mult * weeks / 52)), by = g]
  out <- c(out, EEGradient = coef(lm(r ~ s$z, rr[order(g)]))[2])
  names(out) <- sub('\\..*$', '', names(out)); out
}
target <- empirical(fs$d, fs$n, fs$sf)
saveRDS(c(fs, list(pre = pre, types = types, target = target)), 'data/derived/flow_sample.rds')

# Worker bootstrap shared by Steps 2-3: each draw resamples whole workers (seed 20261101 + draw)
# and re-estimates earnings capacity.
step('1e. Bootstrap re-estimating earnings capacity in', B, 'draws')
boot_ids <- unique(pre$id)
boot <- lapply(seq_len(B), function(b) {
  set.seed(20261101L + b); mult <- data.table(id = sample(boot_ids, length(boot_ids), TRUE))[, .(mult = .N), by = id]
  list(mult = mult, types = scorefit(mult))
})


# ============================================================================================
# 2. Empirical results
# ============================================================================================

# ---- 2a. Table 1: earnings capacity, later allocation and new-employer outcomes -------------
step('2a. Table 1')
table1 <- local({
  wpre <- we$pre; wpost <- we$post; wnew <- we$new
  form <- lw ~ experience + experience2 + factor(occ) + factor(ind) + factor(region) | id + calendar
  # FE2 worker effect, shrunk and standardized, with bootstrap multiplicities.
  classify <- function(dd, multiplicity = NULL) {
    z <- copy(dd); if (is.null(multiplicity)) multiplicity <- data.table(id = unique(z$id), mult = 1L)
    z <- merge(z, multiplicity, by = 'id'); z <- z[mult > 0]
    mod <- feols(form, data = z, weights = ~mult, notes = FALSE, warn = FALSE)
    alpha <- fixef(mod)$id; res <- resid(mod)
    tt <- z[, .(n = .N, mult = mult[1]), by = id]; tt[, raw := unname(alpha[as.character(id)])]
    mu <- weighted.mean(tt$raw, tt$mult); tt[, raw := raw - mu]
    sigma2 <- sum(z$mult * res^2) / (sum(z$mult) - sum(tt$mult) - (mod$nparams - length(alpha)))
    tau2 <- max(0, weighted.mean(tt$raw^2, tt$mult) - weighted.mean(sigma2 / tt$n, tt$mult))
    tt[, alpha := tau2 / (tau2 + sigma2 / n) * raw]
    ss <- sqrt(weighted.mean((tt$alpha - weighted.mean(tt$alpha, tt$mult))^2, tt$mult)); stopifnot(ss > 0)
    tt[, score := (alpha - weighted.mean(alpha, mult)) / ss]; tt
  }
  rhs <- 'score+A+initialedu+initialage+I(initialage^2)+factor(sex)+factor(race)+factor(initialregion)+experience+experience2+factor(calendar)+initiallogs'
  columns <- list(list('lw', 'New destination'), list('large', 'Later panel'), list('logs', 'New destination'))
  # Column estimates; probit average marginal effect (pp) for the large-workplace column.
  estimate <- function(types, multiplicity = NULL, full = FALSE) {
    if (is.null(multiplicity)) multiplicity <- data.table(id = unique(wpre$id), mult = 1L)
    rbindlist(lapply(columns, function(s) {
      v <- merge(if (s[[2]] == 'Later panel') copy(wpost) else copy(wnew), multiplicity, by = 'id')[mult > 0]
      v[, wt := mult / .N, by = id]; v <- merge(v, types[, .(id, score)], by = 'id')
      f <- as.formula(paste(s[[1]], '~', rhs))
      if (s[[1]] == 'large') {
        m <- feglm(f, data = v, weights = ~wt, family = binomial('probit'), notes = FALSE, warn = FALSE)
        XX <- model.matrix(m, type = 'rhs'); eta <- drop(XX %*% coef(m)); est <- 100 * coef(m)['score'] * weighted.mean(dnorm(eta), v$wt)
        fit <- if (full) as.numeric(fitstat(m, 'pr2')[[1]]) else NA_real_; stat <- 'McFadden pseudo-R2'
      } else {
        m <- feols(f, data = v, weights = ~wt, notes = FALSE, warn = FALSE); est <- coef(m)['score']
        fit <- if (full) as.numeric(fitstat(m, 'r2')[[1]]) else NA_real_; stat <- 'R2'
      }
      data.table(Outcome = s[[1]], Sample = s[[2]], Estimate = as.numeric(est), Observations = nobs(m),
                 Workers = uniqueN(v$id), Fit = fit, Statistic = stat)
    }))
  }
  point <- estimate(classify(wpre), full = TRUE)
  # Worker bootstrap (499 draws) re-estimating the worker effects in every draw.
  wfB <- 499L; set.seed(20261031L); persons0 <- sort(unique(wpre$id))
  draws <- replicate(wfB, tabulate(sample.int(length(persons0), length(persons0), replace = TRUE), nbins = length(persons0)), simplify = FALSE)
  bd <- parallel::mclapply(seq_len(wfB), function(i) {
    mult <- data.table(id = persons0, mult = draws[[i]])
    tryCatch(estimate(classify(wpre, mult), mult)[, .(Outcome, Draw = i, Estimate)],
             error = function(e) data.table(Outcome = NA_character_, Draw = i, Estimate = NA_real_))
  }, mc.cores = min(4L, parallel::detectCores()), mc.set.seed = FALSE)
  bd <- rbindlist(bd)
  ci <- bd[is.finite(Estimate), .(Lower = quantile(Estimate, .025), Upper = quantile(Estimate, .975), Draws = .N), by = Outcome]
  stopifnot(all(ci$Draws >= .95 * wfB))
  merge(point, ci, by = 'Outcome', sort = FALSE)
})
fwrite(table1, file.path(out, 'table1.csv'))

# ---- 2b. Two-type split and Table 2, panels A and B -----------------------------------------
# High = earnings capacity above the median of the 5,822-worker population.
step('2b. Table 2, panels A and B')
base_types <- scorefit()
two_type <- base_types[, .(id, score, High = as.integer(score > median(score)))]
# Panel A: 1994-2000 worker-year panel, each worker weighted equally, worker-clustered intervals.
tt_panel <- local({
  d <- merge(copy(we$post), two_type[, .(id, score, High)], by = 'id')
  d[, lw := lw + log(251.107 / cpi$cpi[match(calendar, cpi$year)])]   # 2018 dollars
  d[, wt := 1 / .N, by = id]; setorder(d, id, calendar, month); d
})
sorting_gaps <- local({
  d <- tt_panel
  emp_model <- function(form, term) {
    ff <- feols(form, data = d, weights = ~wt, vcov = ~id, notes = FALSE, warn = FALSE)
    ci <- confint(ff, parm = term, level = .95)
    data.table(Data = unname(coef(ff)[term]), SE = unname(sqrt(diag(vcov(ff)))[term]),
               Lower = as.numeric(ci[1, 1]), Upper = as.numeric(ci[1, 2]), Observations = nobs(ff), Workers = uniqueN(d$id))
  }
  rbind(cbind(Key = 'LargeGap', Moment = 'Large-workplace share, high minus low', emp_model(large ~ High, 'High')),
        cbind(Key = 'LogSizeGap', Moment = 'Log workplace size, high minus low', emp_model(logs ~ High, 'High')),
        cbind(Key = 'WagePremium', Moment = 'Log-wage premium at large workplaces', emp_model(lw ~ large, 'large')))
})
fwrite(sorting_gaps, file.path(out, 'sorting_gaps.csv'))
# Panel B: annual direct employer-change rate, high minus low, on the 1994-2000 flow spells.
ee_gap <- local({
  per <- merge(fs$sf, two_type[, .(id, High)], by = 'id')[state == 'E', .(ee = sum(event == 'EE'), yrs = sum(weeks / 52)), by = .(id, High)]
  gap <- function(p) p[High == 1, sum(ee) / sum(yrs)] - p[High == 0, sum(ee) / sum(yrs)]
  set.seed(20261101L); ids <- unique(per$id)
  bs <- replicate(999, gap(merge(data.table(id = sample(ids, replace = TRUE)), per, by = 'id')))
  g <- gap(per); se <- sd(bs)
  data.table(EEGap = g, SE = se, Lower = g - 1.96 * se, Upper = g + 1.96 * se, Workers = length(ids),
             EEHigh = per[High == 1, sum(ee) / sum(yrs)], EELow = per[High == 0, sum(ee) / sum(yrs)])
})
fwrite(ee_gap, file.path(out, 'ee_gap.csv'))

# ---- 2c. Table 2, panel C and Figure 1(b): two-year transitions -----------------------------
# Interview pairs 1994-2018, ages 25-55, 22-26 months apart. States: U (nonemployment), S and L
# (private main job at a workplace below / at least 100 employees). A crossing between S and L at
# the same employer (growth or shrinkage of the workplace) keeps the origin class.
step('2c. Two-year transitions')
transitions <- local({
  p <- nlsy$panel; fw <- nlsy$wide
  nlsy_get <- function(q, y = NULL) clean(fw[[ref(q, y)]])
  fids <- nlsy_get('CASEID', 1979)
  roundstates <- rbindlist(lapply(seq(1994, 2018, 2), function(y) {
    yy <- nlsy_get('CURDATE~Y', y); yy[which(yy < 100)] <- yy[which(yy < 100)] + 1900; mm <- nlsy_get('CURDATE~M', y)
    ss <- nlsy_get('QES-FIRMSZ2.01', y); ss[ss == 99995 | ss <= 0] <- NA_real_
    cow <- nlsy_get(if (y == 2006) 'COWALL-EMP_REVISED.01' else 'COWALL-EMP.01', y)
    cur <- nlsy_get('QES-23.01', y); emp <- nlsy_get('DOI_EMPLOYED', y)
    data.table(id = fids, year = y, month = yy * 12 + mm - 1, age = nlsy_get('AGEATINT', y),
      state = fcase(emp == 0, 'U', emp == 1 & cur == 1 & cow %in% c(2, 3) & ss >= 100, 'L',
                    emp == 1 & cur == 1 & cow %in% c(2, 3) & ss < 100, 'S', default = NA_character_))
  }))
  # Longitudinal employer number of the main (round) job 1.
  emap <- meta[grepl('^EMPLOYERS_ALL_ID_[0-9]{4}\\.[0-9]{2}$', qname)]
  emap[, `:=`(year = as.integer(sub('.*_([0-9]{4})\\..*', '\\1', qname)), job = as.integer(sub('.*\\.', '', qname)))]
  emap <- emap[year %in% seq(1994, 2018, 2)]
  mainids <- rbindlist(lapply(seq_len(nrow(emap)), function(k) { m <- emap[k]; ii <- which(fw[[m$code]] == 1)
    data.table(id = fids[ii], year = m$year, job = m$job) }))
  stopifnot(!anyDuplicated(mainids[, .(id, year)]))
  roundstates <- merge(roundstates, mainids, by = c('id', 'year'), all.x = TRUE)
  rtypes <- unique(p[!is.na(Q), .(id, Q, A, holdout)]); stopifnot(!anyDuplicated(rtypes$id))
  quart <- function(v, r) findInterval(v, quantile(r, c(.25, .5, .75), names = FALSE, na.rm = TRUE)) + 1L
  rtypes[, qA := quart(A, A[holdout == FALSE])]
  rtypes <- merge(rtypes, base_types[, .(id, paperscore = score)], by = 'id', all.x = TRUE); rtypes[, qP := quart(paperscore, paperscore)]
  roundstates <- merge(roundstates, rtypes, by = 'id'); setorder(roundstates, id, year)
  roundstates[, `:=`(nextyear = shift(year, type = 'lead'), nextmonth = shift(month, type = 'lead'),
                     nextstate = shift(state, type = 'lead'), nextjob = shift(job, type = 'lead')), by = id]
  flow <- roundstates[nextyear == year + 2 & between(age, 25, 55) & between(nextmonth - month, 22, 26) & !is.na(state) & !is.na(nextstate)]
  flow[, cross := state %in% c('S', 'L') & nextstate %in% c('S', 'L') & state != nextstate]
  flow[, crosstype := fcase(!cross, 'None', is.na(job) | is.na(nextjob), 'Unknown employer', job == nextjob, 'Same employer', default = 'Different employer')]
  flow[, nextemp := fifelse(crosstype == 'Same employer', state, nextstate)]
  S <- c('U', 'S', 'L')
  stationary <- function(M) { e <- eigen(t(M)); v <- Re(e$vectors[, which.min(abs(e$values - 1))]); v <- v / sum(v); v[3] / (v[2] + v[3]) }
  # Transition matrices for the bottom and top quartiles; Share_L_row is the part of the stationary
  # large-share gap removed by giving the top quartile the bottom quartile's exits from L.
  decomp <- function(f, qv, w) {
    P <- lapply(1:4, function(q) { ii <- which(f[[qv]] == q); k <- (match(f$state[ii], S) - 1L) * 3L + match(f$nextemp[ii], S)
      M <- matrix(vapply(1:9, function(j) sum(w[ii][k == j]), 0), 3, 3, byrow = TRUE); M / rowSums(M) })
    base <- stationary(P[[4]]) - stationary(P[[1]])
    sw <- vapply(1:3, function(i) { M <- P[[4]]; M[i, ] <- P[[1]][i, ]; 1 - (stationary(M) - stationary(P[[1]])) / base }, 0)
    c(Q1 = stationary(P[[1]]), Q4 = stationary(P[[4]]), Gap = base, Share_U_row = sw[1], Share_S_row = sw[2], Share_L_row = sw[3],
      SL_Q1 = P[[1]][2, 3], SL_Q4 = P[[4]][2, 3], LU_Q1 = P[[1]][3, 1], LU_Q4 = P[[4]][3, 1],
      LS_Q1 = P[[1]][3, 2], LS_Q4 = P[[4]][3, 2], SU_Q1 = P[[1]][2, 1], SU_Q4 = P[[4]][2, 1])
  }
  groups <- c(qP = 'Earnings-capacity quartiles', qA = 'AFQT quartiles')
  rbindlist(lapply(names(groups), function(qv) {
    ff <- flow[!is.na(get(qv))]; pt <- decomp(ff, qv, rep(1, nrow(ff))); fid <- unique(ff$id); pos <- match(ff$id, fid)
    set.seed(791026L)   # worker resampling with quartiles held fixed
    bd <- t(vapply(1:B, function(b) { w <- tabulate(sample.int(length(fid), length(fid), TRUE), nbins = length(fid))
      tryCatch(decomp(ff, qv, w[pos]), error = function(e) rep(NA_real_, length(pt))) }, pt))
    data.table(Grouping = groups[[qv]], Quantity = names(pt), Estimate = unname(pt),
               Lower = apply(bd, 2, quantile, .025, na.rm = TRUE), Upper = apply(bd, 2, quantile, .975, na.rm = TRUE),
               Valid = colSums(is.finite(bd)), Pairs = nrow(ff), Workers = length(fid))
  }))
})
fwrite(transitions, file.path(out, 'transitions.csv'))

# ---- 2d. Tables 3 and 4 (data): flows and separation hazards ---------------------------
step('2d. Flows and separation hazards')
flows <- local({
  bd <- t(vapply(boot, function(x) { ss <- merge(fs$sf, x$mult, by = 'id')
    c(UE = flow_rate(ss, 'UE'), EE = flow_rate(ss, 'EE'), EU = flow_rate(ss, 'EU')) }, numeric(3)))
  data.table(Key = c('UE', 'EE', 'EU', 'LargeShare'), Data = unname(target[c('UE', 'EE', 'EU', 'LargeShare')]),
             Lower = c(apply(bd, 2, quantile, .025), NA), Upper = c(apply(bd, 2, quantile, .975), NA))
})
fwrite(flows, file.path(out, 'flows.csv'))
# Employment spells 1994-2000 split into spell-years; tenure from employer start dates; experience
# interpolated from the 1994-2000 wage reports.
spell_years <- local({
  n <- fs$n; d <- fs$d; wide <- nlsy$wide
  smap <- meta[grepl('^EMPLOYERS_ALL_STARTDATE_ORIGINAL\\.[0-9]{2}~[MY]$', qname)]
  smap[, `:=`(job = as.integer(sub('^.*\\.([0-9]{2})~.*$', '\\1', qname)), part = sub('^.*~', '', qname))]
  starts <- dcast(rbindlist(lapply(seq_len(nrow(smap)), function(k) { m <- smap[k]
    data.table(id = nlsy$ids, job = m$job, part = m$part, v = clean(wide[[m$code]])) })), id + job ~ part, value.var = 'v')
  starts[Y < 100, Y := Y + 1900]; starts[, startmonth := fifelse(M %in% 1:12 & !is.na(Y), Y * 12 + M - 1, NA_real_)]
  starts <- starts[, .(id, job, startmonth)]
  workers <- unique(rbind(n, d, fill = TRUE)[, .(id, A, initialedu, initialage, sex, race, initialregion, initiallogs)], by = 'id')
  expfit <- d[, .(e0 = if (.N > 1) coef(lm(experience ~ I(calendar + month / 12)))[1] else experience[1] - (calendar[1] + month[1] / 12),
                  e1 = if (.N > 1) coef(lm(experience ~ I(calendar + month / 12)))[2] else 1), by = id]
  jobattr <- unique(rbind(d[, .(id, job, ind, calendar)], n[, .(id, job, ind, calendar)], fs$pairs[, .(id, job, ind, calendar)])[!is.na(ind)][order(id, job, calendar)], by = c('id', 'job'))[, .(id, job, ind)]
  es <- merge(fs$sf[state == 'E' & !is.na(size) & job > 0], starts, by = c('id', 'job'), all.x = TRUE)
  week_month <- function(w) as.numeric(format(as.Date('1978-01-01') + 7 * w, '%Y')) * 12 + as.numeric(format(as.Date('1978-01-01') + 7 * w, '%m')) - 1
  ep <- es[, { a <- as.numeric(seq(startweek, endweek, 52)); b <- pmin(a + 51, as.numeric(endweek)); .(pstart = a, pend = b, last = b == endweek) },
           by = .(spell_id, id, job, size, event, reason, startmonth)]
  ep[, `:=`(exposure = (pend - pstart + 1) / 52, EU = as.integer(last & event == 'EU'), EE = as.integer(last & event == 'EE'))]
  ep[, EUinv := as.integer(EU == 1 & reason %in% 1:5)]   # layoff, plant closing, discharge
  ep[, `:=`(t = 1978 + (pstart * 7) / 365.25, calendar = as.integer(format(as.Date('1978-01-01') + 7 * pstart, '%Y')))]
  ep[, tenure := pmax(0, (week_month(pstart) - startmonth) / 12)]
  ep[, `:=`(large = as.integer(size >= 100), logs = log(size))]
  ep <- merge(ep, workers, by = 'id'); ep <- merge(ep, expfit, by = 'id'); ep[, experience := pmax(0, e0 + e1 * t)]; ep[, experience2 := experience^2]
  ep <- merge(ep, jobattr, by = c('id', 'job'), all.x = TRUE); ep[is.na(ind), ind := 'Unknown']
  ep <- ep[id %in% base_types$id & !is.na(tenure) & complete.cases(ep[, .(A, initialedu, initialage, sex, race, initialregion, initiallogs, experience)])]
  stopifnot(ep[large == 1, .N] == 10217L, ep[large == 1, uniqueN(id)] == 2057L)
  ep
})
nlsy$wide <- NULL; nlsy$status <- NULL; invisible(gc())
afqt <- unique(rbind(fs$n[, .(id, A)], fs$d[, .(id, A)], fs$pairs[, .(id, A)], nlsy$panel[, .(id, A)])[!is.na(A)], by = 'id')
median_split <- function(types) {
  t <- merge(types[, .(id, score, mult)], afqt, by = 'id', all.x = TRUE)
  qc <- wq(t$score, t$mult, .5); ac <- wq(t$A[!is.na(t$A)], t$mult[!is.na(t$A)], .5)
  t[, `:=`(HighQ = as.integer(score > qc), HighA = fifelse(is.na(A), NA_integer_, as.integer(A > ac)))]; t
}
base_split <- median_split(base_types)
stopifnot(all(merge(base_split, two_type, by = 'id')[, HighQ == High]))
# Tables 3 and 4: Poisson hazard ratios, high/low, with calendar-year effects and a log-exposure offset.
hazards <- local({
  samples <- list(Large = spell_years[large == 1], Small = spell_years[large == 0], All = spell_years)
  specs <- CJ(Sample = names(samples), Event = c('EU', 'EUinv', 'EE'), Split = c('HighQ', 'HighA'), sorted = FALSE)
  estimate <- function(sp, se = TRUE) {
    ss <- lapply(samples, function(z) { z <- merge(z, sp[, .(id, HighQ, HighA, wt = mult)], by = 'id'); z[, wt := as.numeric(wt)]; z })
    rbindlist(lapply(seq_len(nrow(specs)), function(i) { s <- specs[i]; z <- ss[[s$Sample]]; z <- z[!is.na(z[[s$Split]])]
      f <- tryCatch(fepois(as.formula(paste0(s$Event, '~', s$Split, '|calendar')), z, weights = ~wt, offset = ~log(exposure), vcov = ~id, notes = FALSE, warn = FALSE), error = function(e) NULL)
      if (is.null(f)) return(cbind(s, LogHR = NA_real_, SE = NA_real_, N = NA_integer_, Workers = NA_integer_))
      cbind(s, LogHR = unname(coef(f)[s$Split]), SE = if (se) unname(se(f)[s$Split]) else NA_real_, N = nobs(f), Workers = uniqueN(z$id[obs(f)])) }))
  }
  base_split[, mult := 1]
  pt <- estimate(base_split)
  bh <- rbindlist(lapply(seq_len(B), function(b) cbind(Draw = b, estimate(median_split(boot[[b]]$types), FALSE)[, .(Sample, Event, Split, LogHR)])))
  q <- function(v, p) quantile(v, p, na.rm = TRUE, names = FALSE)
  hci <- bh[, .(BootLower = exp(q(LogHR, .025)), BootUpper = exp(q(LogHR, .975)), BootValid = sum(is.finite(LogHR))), by = .(Sample, Event, Split)]
  hz <- merge(pt, hci, by = c('Sample', 'Event', 'Split'), sort = FALSE)
  hz[, .(Block = 'Poisson hazard ratio High/Low', Sample, Split = fifelse(Split == 'HighQ', 'Q median', 'AFQT median'), Event,
         Controls = 'Year FE only', Estimate = exp(LogHR), ClusterLower = exp(LogHR - 1.959964 * SE), ClusterUpper = exp(LogHR + 1.959964 * SE),
         BootLower, BootUpper, BootValid, N, Workers)]
})
fwrite(hazards, file.path(out, 'median_split.csv'))

# ---- 2e. Appendix B: continuous earnings capacity and exit to nonemployment -----------------
step('2e. Appendix B')
separation_continuous <- local({
  ep <- merge(spell_years, base_types[, .(id, score, wt = mult)], by = 'id')
  eL <- ep[large == 1]
  fml <- as.formula(paste0('EU~score+log1p(tenure)+tenure+logs+factor(ind)+', controls))
  fit <- function(z) fepois(fml, z, weights = ~wt, offset = ~log(exposure), vcov = ~id, notes = FALSE, warn = FALSE)
  f <- fit(eL); ct <- coeftable(f)
  bd <- vapply(boot, function(x) { z <- copy(eL); z[, c('score', 'wt') := NULL]; z <- merge(z, x$types[, .(id, score, wt = mult)], by = 'id')
    tryCatch(unname(coef(fit(z))['score']), error = function(e) NA_real_) }, 0)
  data.table(Key = 'R2_EU_Q', Term = 'score', Estimate = ct['score', 1], SE = ct['score', 2], N = nobs(f), Workers = uniqueN(eL$id[obs(f)]),
             BootLower = quantile(bd, .025, na.rm = TRUE), BootUpper = quantile(bd, .975, na.rm = TRUE), BootValid = sum(is.finite(bd)))
})
fwrite(separation_continuous, file.path(out, 'separation_continuous.csv'))
# Robustness: workplace-size cutoffs of 50, 200 and 500 employees.
thresholds <- local({
  post <- merge(copy(we$post), two_type[, .(id, High)], by = 'id'); post[, wt := 1 / .N, by = id]
  stopifnot(nrow(post) == 14148L, uniqueN(post$id) == 4588L)
  ep <- merge(spell_years, base_split[, .(id, HighQ, HighA)], by = 'id')
  rbindlist(lapply(c(50, 100, 200, 500), function(cut) {
    post[, big := as.integer(size >= cut)]
    g <- feols(big ~ High, post, weights = ~wt, vcov = ~id, notes = FALSE)
    hr <- function(z, split) { f <- fepois(as.formula(paste0('EU~', split, '|calendar')), z, offset = ~log(exposure), vcov = ~id, notes = FALSE, warn = FALSE)
      b <- coef(f)[split]; s <- se(f)[split]; c(exp(b), exp(b - 1.959964 * s), exp(b + 1.959964 * s)) }
    L <- ep[size >= cut]; S <- ep[size < cut]
    hl <- hr(L, 'HighQ'); hs <- hr(S, 'HighQ'); ha <- hr(L[!is.na(HighA)], 'HighA')
    data.table(Threshold = cut, LargeShare = post[, weighted.mean(big, wt)],
      Gap = 100 * coef(g)['High'], GapLo = 100 * (coef(g)['High'] - 1.959964 * se(g)['High']), GapHi = 100 * (coef(g)['High'] + 1.959964 * se(g)['High']),
      EULarge = hl[1], EULargeLo = hl[2], EULargeHi = hl[3], EUSmall = hs[1], EUSmallLo = hs[2], EUSmallHi = hs[3],
      EULargeAFQT = ha[1], EULargeAFQTLo = ha[2], EULargeAFQTHi = ha[3], LargeSpellYears = nrow(L), LargeWorkers = uniqueN(L$id))
  }))
})
fwrite(thresholds, file.path(out, 'thresholds.csv'))

# ---- 2f. Figure 1(a): new-employer size by earnings-capacity quintile -----------------------
# Adjusted mean log size from a regression on quintile indicators and the Table 1 controls.
step('2f. Figure 1(a)')
quintile_profile <- local({
  n <- fs$n
  groupformula <- as.formula(paste('~g+', controls))
  groupmeans <- function(z) {
    X <- model.matrix(groupformula, z); qq <- qr(X * sqrt(z$wt)); b <- qr.coef(qq, z$logs * sqrt(z$wt)); b[is.na(b)] <- 0
    vapply(1:5, function(group_value) { zz <- copy(z); zz[, g := factor(group_value, levels = 1:5)]
      xx <- model.matrix(groupformula, zz); sum(colSums(xx * z$wt) / sum(z$wt) * b) }, 0.)
  }
  pz <- copy(n); pz[, g := factor(g, levels = 1:5)]; point <- groupmeans(pz)
  base <- as.data.frame(n)[, setdiff(names(n), c('score', 'g'))]
  gb <- t(vapply(boot, function(x) { bt <- copy(x$types); cuts <- vapply(c(.2, .4, .6, .8), function(p) wq(bt$score, bt$mult, p), 0.)
    bt[, g := findInterval(score, cuts, left.open = TRUE) + 1L]
    z <- merge(as.data.table(base), bt, by = 'id'); z[, wt := mult]; z[, g := factor(g, levels = 1:5)]; groupmeans(z) }, numeric(5)))
  data.table(Quintile = 1:5, Data = point, Lower = apply(gb, 2, quantile, .025), Upper = apply(gb, 2, quantile, .975),
             Workers = n[, .N, by = g][order(g)]$N)
})
fwrite(quintile_profile, file.path(out, 'quintile_profile.csv'))


# ============================================================================================
# 3. Alternative models (calibration footnote and Figure B2)
# ============================================================================================

# ---- 3a. Endogenous search with additive or complementary production -----------------------
# Two worker types and a continuum of wage-posting firms (Burdett-Mortensen with costly search
# effort). Three parameters fit the training-sample UE and EE rates and the high-low log-wage gap
# exactly; the sorting gap and the employer-change gap are then compared with the data.
step('3a. Endogenous-search benchmarks')
alternatives <- local({
  sp <- spells; d <- tt_panel
  rates <- function(x) c(UE = x[event == 'UE', .N] / (x[state == 'U', sum(weeks)] / 52),
                         EU = x[event == 'EU', .N] / (x[state == 'E', sum(weeks)] / 52),
                         EE = x[event == 'EE', .N] / (x[state == 'E', sum(weeks)] / 52))
  rt <- rates(sp[split == 'Training'])
  trap <- function(q, x) sum(diff(q) * (head(x, -1) + tail(x, -1)) / 2)
  cumtrap <- function(q, x) c(0, cumsum(diff(q) * (head(x, -1) + tail(x, -1)) / 2))
  firm_output <- function(p, q) p$p0 + p$B * q
  firm_slope <- function(p, q) p$B
  # Closed-form wage margin without search effort (used to start the shooting algorithm).
  analytic <- function(p, a, q) {
    d <- function(z) p$delta + p$le * (1 - z)
    im <- integrate(function(z) (1 - z) * 2 * p$le * d(z) / (d(0)^2 * (p$rho + d(z))), 0, 1)$value
    ip <- integrate(function(z) (1 - z) * 2 * p$le * p$B * z / (d(0) * (p$rho + d(z))), 0, 1)$value
    m0 <- (a + p$p0 - p$b - (p$lu - p$le) * ip) / (1 + (p$lu - p$le) * im)
    m <- m0 * d(q)^2 / d(0)^2 + p$B * d(q) * q / d(0)
    list(m = m, w = a + p$p0 + p$B * q - m, m0 = m0)
  }
  # Equilibrium for one worker type: shoot on the wage margin m and the search gain J from q = 1.
  solve_type <- function(p, a, N = 401L) {
    thetaU <- p$eps * p$kU; thetaE <- p$eps * p$kE
    q <- seq(0, 1, length.out = N)
    if (analytic(p, a, c(0, 1))$m0 <= 0) stop('M0 endpoint outside all-active class')
    rhs <- function(q, y, unused) {
      m <- y[1]; J <- y[2]; h <- p$le + thetaE * J; d <- p$delta + h * (1 - q)
      den <- d - thetaE * m * (1 - q)^2 / (p$rho + d)
      if (!is.finite(den) || den <= 0 || h <= 0) stop('Nonregular branch')
      wp <- 2 * m * h / den
      list(c(firm_slope(p, q) - wp, -(1 - q) * wp / (p$rho + d)))
    }
    shoot <- function(t, full = FALSE) {
      sol <- suppressWarnings(ode(c(m = t, J = 0), rev(q), rhs, NULL, rtol = 2e-9, atol = 2e-10))
      if (nrow(sol) != N) stop('Incomplete integration')
      z <- sol[N, ]; res <- z['m'] - (a + p$p0 - p$b) + (p$lu - p$le) * z['J'] + (thetaU - thetaE) * z['J']^2 / 2
      if (full) return(list(sol = sol[N:1, ], res = unname(res)))
      unname(res)
    }
    t0 <- tail(analytic(modifyList(p, list(eps = 0)), a, q)$m, 1)
    lo <- 0; flo <- shoot(lo); hi <- max(t0, 1e-5); fhi <- tryCatch(shoot(hi), error = function(e) NA_real_)
    if (is.na(fhi) || flo * fhi > 0) {
      left <- 0; right <- hi; bad <- Inf; found <- FALSE
      for (it in 1:70) {
        ft <- tryCatch(shoot(right), error = function(e) NA_real_)
        if (is.finite(ft) && flo * ft <= 0) { lo <- left; hi <- right; found <- TRUE; break }
        if (is.finite(ft)) { left <- right; flo <- ft } else bad <- right
        right <- if (is.finite(bad)) (left + bad) / 2 else right * 2
      }
      if (!found) stop('No regular shooting bracket')
    }
    root <- uniroot(shoot, c(lo, hi), tol = 1e-10)$root
    zz <- shoot(root, TRUE); m <- zz$sol[, 'm']; J <- zz$sol[, 'J']
    h <- p$le + thetaE * J; d <- p$delta + h * (1 - q)
    den <- d - thetaE * m * (1 - q)^2 / (p$rho + d)
    if (min(m) <= 0 || min(J) < -1e-8 || min(den) <= 0) stop('Outside all-active regular class')
    w <- a + firm_output(p, q) - m
    hu <- p$lu + thetaU * J[1]; u <- p$delta / (p$delta + hu)
    H <- u * hu * exp(cumtrap(q, h / d)); n <- H / d
    list(q = q, m = m, J = J, h = h, d = d, w = w, hu = hu, u = u, n = n)
  }
  # Complementarity kappa raises the firm-productivity slope for the high type: B (1 + kappa a / p0).
  type_parameters <- function(p, a) { if (!is.null(p$complementarity)) p$B <- p$B * (1 + p$complementarity * a / p$p0); p }
  solve_eq <- function(p, N = 401L) list(p = p, t = lapply(p$a, function(a) solve_type(type_parameters(p, a), a, N)))
  metrics <- function(e) {
    p <- e$p; q <- e$t[[1]]$q
    size <- p$M * Reduce('+', Map(function(t, mu) mu * t$n, e$t, p$mu))
    surv <- function(t, q0) { h <- p$delta * exp(cumtrap(q, t$h / t$d)); (1 - q0) * approx(q, h, xout = q0)$y / p$delta }
    cut <- if (min(size) >= 100) 0 else if (max(size) < 100) 1 else approx(size, q, xout = 100)$y
    u <- vapply(e$t, function(t) t$u, 0.)
    ee <- vapply(e$t, function(t) trap(q, t$n * t$h * (1 - q)) / (1 - t$u), 0.)
    emp <- p$mu * (1 - u); UE <- sum(p$mu * u * vapply(e$t, function(t) t$hu, 0.)) / sum(p$mu * u)
    list(UE = UE, EE = sum(emp * ee) / sum(emp), EEGap = tail(ee, 1) - ee[1])
  }
  wquant <- function(x, w, prob) { o <- order(x); approx(cumsum(w[o]) / sum(w), x[o], xout = prob, rule = 2)$y }
  gap <- function(y, high, w) weighted.mean(y[high == 1], w[high == 1]) - weighted.mean(y[high == 0], w[high == 0])
  emp_share <- d[, sum(wt * High) / sum(wt)]
  mu <- c(mean(two_type$High == 0), mean(two_type$High == 1))
  size_target <- weighted.mean(d$large, d$wt)
  mt <- c(UE = unname(rt['UE']), EE = unname(rt['EE']), Gap = gap(d$lw, d$High, d$wt))
  money_target <- wquant(exp(d$lw), d$wt, .5)
  # Model counterparts of the data moments, employment-weighted with the observed type shares.
  min_stats <- function(e) {
    p <- e$p; q <- e$t[[1]]$q; dq <- c(.5, rep(1, length(q) - 2), .5) * diff(q)[1]
    sz <- p$M * Reduce('+', Map(function(t, mu) mu * t$n, e$t, p$mu))
    z <- rbindlist(lapply(1:2, function(j) { t <- e$t[[j]]; data.table(High = j - 1L, lw = log(t$w),
      wt = dq * t$n / sum(dq * t$n) * c(1 - emp_share, emp_share)[j]) }))
    z[, wt := wt / sum(wt)]
    # Large-workplace share by type, integrated through the rank cutoff of size 100.
    cut <- if (min(sz) >= 100) 0 else if (max(sz) < 100) 1 else approx(sz, q, 100)$y
    lg <- vapply(e$t, function(t) (1 - cut) * exp(approx(q, cumtrap(q, t$h / t$d), cut)$y), 0.)
    c(Median = wquant(exp(z$lw), z$wt, .5), LargeGap = lg[2] - lg[1], EEGap = metrics(e)$EEGap)
  }
  make_min <- function(v, complementarity = 0) list(lu = exp(v[1]), le = exp(v[1]), eps = exp(v[2]), a = c(0, exp(v[3])),
    mu = mu, p0 = 1, B = 1, b = .4, delta = unname(rt['EU']), rho = .05, kU = 1, kE = 1, M = 100, complementarity = complementarity)
  fit_min <- function(start, N = 121L, maxit = 650L, complementarity = 0) {
    obj <- function(v, ret = FALSE) {
      if (any(!is.finite(v)) || any(v < -14) || any(v > 10)) return(if (ret) NULL else 1e5 + sum(v^2))
      e <- tryCatch(solve_eq(make_min(v, complementarity), N), error = function(e) NULL)
      if (is.null(e) || any(vapply(e$t, function(t) min(t$w) <= 0, TRUE))) return(if (ret) NULL else 1e5 + sum(v^2))
      rr <- metrics(e)
      gm <- vapply(e$t, function(t) trap(t$q, t$n * log(t$w)) / trap(t$q, t$n), 0.)
      mm <- c(UE = rr$UE, EE = rr$EE, Gap = gm[2] - gm[1])
      loss <- sum(log(mm / mt)^2)
      if (ret) return(list(e = e, m = mm, loss = loss, par = v))
      loss
    }
    opt <- optim(start, obj, method = 'Nelder-Mead', control = list(maxit = maxit, reltol = 1e-10))
    z <- obj(opt$par, TRUE); if (is.null(z)) return(list(loss = Inf)); z
  }
  fit_case <- function(starts, complementarity) {
    trials <- lapply(starts, fit_min, complementarity = complementarity)
    best <- trials[[which.min(vapply(trials, function(z) z$loss, 0.))]]
    if (!is.finite(best$loss)) stop('No regular candidate')
    fit_min(best$par, N = 801L, maxit = 350L, complementarity = complementarity)
  }
  # Rescale money (median wage) and firm mass (large-workplace share), then compute the moments.
  evaluate <- function(raw) {
    p <- raw$e$p; e <- solve_eq(p, 3201L)
    money <- money_target / min_stats(e)['Median']
    p$a <- p$a * money; p$p0 <- p$p0 * money; p$B <- p$B * money; p$b <- p$b * money; p$eps <- p$eps / money
    e <- solve_eq(p, 3201L); q <- e$t[[1]]$q
    cut <- uniroot(function(x) sum(c(1 - emp_share, emp_share) * vapply(e$t, function(t)
      (1 - x) * exp(approx(q, cumtrap(q, t$h / t$d), x)$y), 0.)) - size_target, c(0, 1), tol = 1e-11)$root
    e$p$M <- 100 / approx(q, Reduce('+', Map(function(t, mu) mu * t$n, e$t, p$mu)), cut)$y
    c(min_stats(e)[c('LargeGap', 'EEGap')], Loss = raw$loss)
  }
  additive <- fit_case(list(log(c(.03, .3, 1)), log(c(.1, .2, 2)), log(c(.005, 1, .5))), 0)
  # Complementary production: continue from the additive fit through kappa = 0, 1 and 3.
  k0 <- fit_case(list(additive$par), 0)
  alternate <- additive$par; alternate[3] <- alternate[3] - log1p(1)
  k1 <- fit_case(list(k0$par, alternate), 1)
  k3 <- fit_case(list(k1$par), 3)
  rbind(data.table(Model = 'Endogenous search, additive production', t(evaluate(additive))),
        data.table(Model = 'Endogenous search, complementary production (kappa = 3)', t(evaluate(k3))))
})

# ---- 3b. Unequal offer access (additive wage posting, five earnings-capacity types) --------
# Offer arrival rates rise with earnings capacity at gradient eta. eta and the productivity span
# fit the sorting and wage-portability slopes, and the offer baselines fit UE and EE; the
# employer-change gradient across types is then compared with the data.
step('3b. Offer-access benchmark')
offer_access <- local({
  d <- fs$d; n <- fs$n
  proj <- function(z) { X <- model.matrix(formula_for('real_lw'), z); i <- which(colnames(X) == 'score'); qrw <- qr(X * sqrt(z$wt))
    list(X = X, weights = z$wt, score = i, qr = qrw) }
  PD <- proj(d); PN <- proj(n)
  slope <- function(y, P) qr.coef(P$qr, y * sqrt(P$weights))[P$score]
  partial_resid <- function(y, P) { b <- qr.coef(P$qr, y * sqrt(P$weights)); b[is.na(b)] <- 0; y - drop(P$X %*% b) + b[P$score] * P$X[, P$score] }
  mu <- fs$people[, .N, by = g][order(g)]$N; mu <- mu / sum(mu)
  delta <- unname(target['EU']); rho <- -log(.95); home <- 0
  trap <- function(q, x) sum(diff(q) * (head(x, -1) + tail(x, -1)) / 2)
  cumtrap <- function(q, x) c(0, cumsum(diff(q) * (head(x, -1) + tail(x, -1)) / 2))
  # Burdett-Mortensen wages for each type, with type-specific offer rates.
  equilibrium <- function(v, N = 401) {
    lu0 <- exp(v[1]); le0 <- exp(v[2]); eta <- v[3]
    Aspan <- exp(v[4]); B <- exp(v[5]); q <- seq(0, 1, length.out = N)
    lu <- lu0 * exp(eta * support$z); le <- le0 * exp(eta * support$z); a <- Aspan * support$aunit
    if (any(!is.finite(c(lu, le, a, B))) || max(c(lu, le)) > 100 || min(c(lu, le)) < 1e-5) stop('Invalid rates')
    tt <- lapply(1:5, function(g) { D <- delta + le[g] * (1 - q); d0 <- D[1]
      im <- trap(q, (1 - q) * 2 * le[g] * D / (d0^2 * (rho + D)))
      ip <- trap(q, (1 - q) * 2 * le[g] * B * q / (d0 * (rho + D)))
      m0 <- (a[g] + 1 - home - (lu[g] - le[g]) * ip) / (1 + (lu[g] - le[g]) * im)
      if (m0 <= 0) stop('Outside all-active equilibrium')
      margin <- m0 * D^2 / d0^2 + B * D * q / d0; w <- a[g] + 1 + B * q - margin
      if (min(w) <= 0 || any(diff(w) < -1e-8)) stop('Invalid wages')
      u <- delta / (delta + lu[g]); G <- delta * q / D; dens <- delta * (delta + le[g]) / D^2
      list(w = w, u = u, G = G, dens = dens, n = (1 - u) * dens)
    })
    emp <- mu * vapply(tt, function(t) 1 - t$u, 0.); emp <- emp / sum(emp)
    sizebase <- Reduce('+', Map(function(t, m) m * t$n, tt, mu))
    # Workplace mass is anchored to the overall large-workplace share.
    mixG <- Reduce('+', Map(function(t, m) m * t$G, tt, emp)); cut <- approx(mixG, q, 1 - target['LargeShare'])$y
    M <- 100 / approx(q, sizebase, cut)$y; size <- M * sizebase
    list(q = q, tt = tt, lu = lu, le = le, emp = emp, size = size, mixG = mixG, cut = cut)
  }
  # Transient employment CDF from an initially employed worker at rank q0.
  transition <- function(q, T, q0, lu, le) {
    D <- delta + le * (1 - q); aa <- delta + lu
    E <- exp(-outer(T, D)); EA <- exp(-aa * T)
    den <- D - aa; ratio <- sweep(EA - E, 2, den, '/')
    near <- abs(den) < 1e-9; if (any(near)) ratio[, near] <- T * exp(-aa * T)
    I <- sweep(1 - E, 2, D, '/') - ratio
    out <- E * (outer(q0, q, '<=') * 1) + sweep(I, 2, lu * q * delta / aa, '*')
    out[, q == 0] <- 0; out
  }
  # Expected observations conditional on employment; new destinations condition on a change.
  predict_rows <- function(e, rows, new = FALSE, N = 151) {
    edges <- seq(0, 1, length.out = N + 1); mid <- (head(edges, -1) + tail(edges, -1)) / 2
    ls <- log(approx(e$q, e$size, mid)$y); large <- as.numeric(mid >= e$cut)
    out <- matrix(NA_real_, nrow(rows), 5, dimnames = list(NULL, c('lw', 'lw2', 'logs', 'large', 'employment')))
    q0 <- approx(e$mixG, e$q, rows$v0, rule = 2)$y
    for (g in 1:5) { ix <- which(rows$g == g); T <- if (new) rows$newhorizon[ix] else rows$horizon[ix]
      F <- transition(edges, T, q0[ix], e$lu[g], e$le[g]); mass <- F[, -1, drop = FALSE] - F[, -ncol(F), drop = FALSE]
      atom <- exp(-(delta + e$le[g] * (1 - q0[ix])) * T); bin <- pmin(N, pmax(1, findInterval(q0[ix], edges)))
      mass[cbind(seq_along(ix), bin)] <- mass[cbind(seq_along(ix), bin)] - atom
      if (min(mass) < -1e-7) stop('Negative transition mass'); mass <- pmax(mass, 0)
      lw <- log(approx(e$q, e$tt[[g]]$w, mid)$y)
      den <- rowSums(mass); num <- cbind(drop(mass %*% lw), drop(mass %*% (lw^2)), drop(mass %*% ls), drop(mass %*% large))
      if (!new) { w0 <- log(approx(e$q, e$tt[[g]]$w, q0[ix])$y); s0 <- log(approx(e$q, e$size, q0[ix])$y)
        num <- num + atom * cbind(w0, w0^2, s0, as.numeric(q0[ix] >= e$cut)); den <- den + atom }
      Fcut <- as.numeric(transition(e$cut, T, q0[ix], e$lu[g], e$le[g]))
      totalE <- 1 - delta / (delta + e$lu[g]) * (1 - exp(-(delta + e$lu[g]) * T))
      num[, 4] <- totalE - Fcut - if (new) atom * as.numeric(q0[ix] > e$cut) else 0
      out[ix, ] <- cbind(num / den, den)
    }
    out
  }
  modelmom <- function(e, N = 151) {
    P <- predict_rows(e, d, FALSE, N); PNN <- predict_rows(e, n, TRUE, N)
    k <- e$le / delta; ee <- delta * ((1 + k) / k * log1p(k) - 1)
    c(Portability = unname(slope(PNN[, 'lw'], PN)), Sorting = unname(slope(P[, 'large'], PD)),
      EEGradient = unname(coef(lm(ee ~ support$z))[2]))
  }
  # Offer baselines match the pooled UE and EE rates given eta.
  baselines <- function(eta) {
    ur <- delta / (delta + target['UE']); fac <- exp(eta * support$z)
    lu <- uniroot(function(x) sum(mu * delta / (delta + exp(x) * fac)) - ur, log(c(1e-5, 100)), tol = 1e-11)$root
    emp <- mu * (1 - delta / (delta + exp(lu) * fac)); emp <- emp / sum(emp)
    le <- uniroot(function(x) { k <- exp(x) * fac / delta; sum(emp * delta * ((1 + k) / k * log1p(k) - 1)) - target['EE'] }, log(c(1e-5, 100)), tol = 1e-11)$root
    c(lu, le)
  }
  build <- function(eta, logA = 0) equilibrium(c(baselines(eta), eta, logA, log(0)), N = 1601)
  eta <- uniroot(function(eta) modelmom(build(eta), 801)['Sorting'] - target['Sorting'], c(-.5, 1), tol = 1e-8)$root
  aa <- uniroot(function(logA) modelmom(build(eta, logA), 801)['Portability'] - target['Portability'], log(c(.001, 100)), tol = 1e-8)$root
  m <- modelmom(build(eta, aa), 801)
  data.table(Model = 'Unequal offer access, additive production', Eta = eta, EEGradient = unname(m['EEGradient']),
             DataEEGradient = unname(target['EEGradient']))
})
fwrite(rbind(alternatives, offer_access, fill = TRUE), file.path(out, 'alternative_models.csv'))


# ============================================================================================
# 4. Calibrated screening model (screening_model.py)
# ============================================================================================
step('4. Screening model')
write_json(list(UE = target[['UE']], EE = target[['EE']], EU = target[['EU']],
                LargeGap = sorting_gaps[Key == 'LargeGap', Data], LargeGapLo = sorting_gaps[Key == 'LargeGap', Lower],
                LargeGapHi = sorting_gaps[Key == 'LargeGap', Upper],
                EEGap = ee_gap$EEGap, EEGapLo = ee_gap$Lower, EEGapHi = ee_gap$Upper, LargeShare = target[['LargeShare']]),
           file.path(out, 'model_inputs.json'), auto_unbox = TRUE, digits = NA, pretty = TRUE)
status <- system2(python, 'screening_model.py', stdout = file.path(out, 'model', 'run.log'), stderr = file.path(out, 'model', 'run.log'))
if (!identical(status, 0L)) stop('screening_model.py failed; see ', file.path(out, 'model', 'run.log'))


# ============================================================================================
# 5. Figures
# ============================================================================================
step('5. Figures')
local({
  fig <- file.path(out, 'figures'); md <- file.path(out, 'model')
  options(device = function(...) cairo_pdf(tempfile(fileext = '.pdf')))  # text metrics via Cairo, like the output
  set_null_device('agg')
  col_high <- '#2a78d6'; col_low <- '#eb6834'; ink <- '#1a1a1a'; ink2 <- '#52514e'; grid_col <- '#e6e5e1'
  font <- 'STIX Two Text'; type_cols <- c(High = col_high, Low = col_low)
  theme_paper <- function() {
    theme_minimal(base_size = 9, base_family = font) +
      theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2, size = 8), axis.title = element_text(size = 8.5),
            panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
            axis.line.x = element_line(colour = ink2, linewidth = 0.3), axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
            axis.ticks.length = unit(2, 'pt'), strip.text = element_text(size = 8.5, hjust = 0, face = 'italic'),
            legend.position = 'top', legend.justification = 'left', legend.title = element_blank(), legend.text = element_text(size = 8),
            legend.key.height = unit(8, 'pt'), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 6, 2, 2))
  }
  save <- function(p, name, w, h) ggsave(file.path(fig, paste0(name, '.pdf')), p, width = w, height = h, device = cairo_pdf)
  panel <- function(...) plot_grid(..., labels = c('(a)', '(b)', '(c)')[seq_len(...length())], label_fontfamily = font,
                                   label_fontface = 'plain', label_size = 9, hjust = 0, label_x = 0.01, align = 'h', axis = 'tb', nrow = 1)
  # Data intervals shown in Figures B1 and B2.
  gapL <- 100 * sorting_gaps[Key == 'LargeGap', c(Data, Lower, Upper)]; eeg <- c(ee_gap$EEGap, ee_gap$Lower, ee_gap$Upper)
  exitL <- hazards[Sample == 'Large' & Split == 'Q median' & Event == 'EU', 1 / c(ClusterUpper, ClusterLower)]

  # Figure 1(a): new-employer size by quintile of persistent earnings capacity
  f1a <- ggplot(quintile_profile, aes(Quintile, Data)) +
    geom_linerange(aes(ymin = Lower, ymax = Upper), colour = col_high, linewidth = 0.6) + geom_point(colour = col_high, size = 1.8) +
    scale_x_continuous(breaks = 1:5, labels = c('1\nlowest', 2:4, '5\nhighest')) +
    scale_y_continuous(limits = c(3.1, 4.2), breaks = seq(3.2, 4.2, 0.2)) +
    labs(x = 'Quintile of persistent earnings capacity', y = 'Log employees at first new employer') + theme_paper()
  # Figure 1(b): two-year transitions, bottom vs top quartile
  dec <- transitions[Quantity %in% c('LU_Q1', 'LU_Q4', 'SU_Q1', 'SU_Q4', 'LS_Q1', 'LS_Q4', 'SL_Q1', 'SL_Q4')]
  flows_lab <- c(SL = 'Small → large employer', LS = 'Large → small employer', SU = 'Small workplace → nonemployment', LU = 'Large workplace → nonemployment')
  dec[, Flow := factor(flows_lab[substr(Quantity, 1, 2)], levels = flows_lab)]
  dec[, Group := fifelse(grepl('Q1$', Quantity), 'Bottom quartile', 'Top quartile')]
  dec[, Measure := factor(fifelse(Grouping == 'AFQT quartiles', 'AFQT', 'Persistent earnings capacity'), levels = c('Persistent earnings capacity', 'AFQT'))]
  dec[, y := as.numeric(Flow) + fifelse(Group == 'Top quartile', 0.14, -0.14)]
  f1b <- ggplot(dec, aes(100 * Estimate, y, colour = Group, shape = Group)) +
    geom_errorbar(aes(xmin = 100 * Lower, xmax = 100 * Upper), width = 0, linewidth = 0.6, orientation = 'y') +
    geom_point(size = 1.9, fill = 'white', stroke = 0.7) + facet_wrap(~Measure, ncol = 1) +
    scale_colour_manual(values = c('Bottom quartile' = col_low, 'Top quartile' = col_high)) +
    scale_shape_manual(values = c('Bottom quartile' = 21, 'Top quartile' = 17)) +
    scale_y_continuous(breaks = 1:4, labels = levels(dec$Flow), limits = c(0.6, 4.4)) +
    scale_x_continuous(limits = c(3, 16), breaks = seq(4, 16, 4)) + labs(x = 'Two-year transition rate (%)', y = NULL) + theme_paper() +
    theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3), axis.text.y = element_text(colour = ink, size = 8))
  save(panel(f1a, f1b, rel_widths = c(0.8, 1.2)), 'fig1_facts', 6.5, 3.2)

  pts <- fromJSON(file.path(md, 'fig_points.json'))   # model points for Figure B2

  # Figure B2: sorting gap and employer-change gap, data versus models
  mm <- data.table(
    Model = c('Endogenous search,\nadditive production', 'Complementary\nproduction (κ = 3)', 'Compression,\nperfect screening', 'Compression,\ncalibrated'),
    x = c(100 * alternatives$LargeGap, 100 * pts$perfect$LargeGap, 100 * pts$calibrated$LargeGap),
    y = c(alternatives$EEGap, pts$perfect$EEGap, pts$calibrated$EEGap),
    shape = c(22, 24, 23, 21), hj = c(0, 1, 1, 0), nx = c(0.5, -0.5, -0.65, 0.5), ny = c(0.0009, 0.0006, -0.0003, -0.0012))
  f3 <- ggplot() +
    annotate('rect', xmin = gapL[2], xmax = gapL[3], ymin = eeg[2], ymax = eeg[3], fill = col_high, alpha = 0.10) +
    geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
    annotate('segment', x = gapL[1], xend = gapL[1], y = eeg[2], yend = eeg[3], colour = col_high, linewidth = 0.6) +
    annotate('segment', x = gapL[2], xend = gapL[3], y = eeg[1], yend = eeg[1], colour = col_high, linewidth = 0.6) +
    annotate('point', x = gapL[1], y = eeg[1], colour = col_high, size = 2.2) +
    annotate('text', x = 13.9, y = 0.0120, label = 'Data and 95% CIs', family = font, size = 2.9, colour = col_high, hjust = 1, vjust = 0) +
    annotate('segment', x = mm$x[3], y = mm$y[3], xend = mm$x[4] - 0.15, yend = mm$y[4] + 0.0004, colour = ink2, linewidth = 0.35,
             arrow = arrow(length = unit(4, 'pt'), type = 'closed')) +
    annotate('text', x = 10.2, y = -0.0035, label = 'more screening\nerror', family = font, size = 2.5, colour = ink2, hjust = 1, lineheight = 0.9, fontface = 'italic') +
    geom_point(data = mm, aes(x, y, shape = I(shape)), colour = ink, fill = 'white', size = 2.2, stroke = 0.7) +
    geom_text(data = mm, aes(x + nx, y + ny, label = Model, hjust = hj), family = font, size = 2.7, colour = ink, lineheight = 0.9) +
    scale_x_continuous(limits = c(0, 15), breaks = seq(0, 15, 3)) + scale_y_continuous(limits = c(-0.0105, 0.0135), breaks = seq(-0.01, 0.0125, 0.005)) +
    labs(x = 'Large-workplace share, high minus low (percentage points)', y = 'Direct moves per year, high minus low') +
    theme_paper() + theme(panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3))
  save(f3, 'fig3_test', 4.6, 3.1)

  # Figure 2: counterfactual outcomes along the compression wedge (computed points every 0.25)
  wg <- fread(file.path(md, 'fig_wedge.csv'))[abs(wedge * 4 - round(wedge * 4)) < 1e-6]
  xs <- scale_x_continuous(breaks = 0:2 * 1, limits = c(0, 2.5)); xl <- labs(x = 'Compression wedge (baseline = 1)')
  marks <- function(p) p + geom_vline(xintercept = c(1, 1.5), colour = ink2, linewidth = 0.3, linetype = c('solid', '22'))
  vlab <- function(y) list(annotate('text', x = 0.97, y = y, label = 'baseline', family = font, size = 2.3, colour = ink2, hjust = 1),
                           annotate('text', x = 1.53, y = y, label = '×1.5', family = font, size = 2.3, colour = ink2, hjust = 0))
  type_scales <- list(scale_colour_manual(values = type_cols, labels = c('High ability', 'Low ability')),
                      scale_shape_manual(values = c(High = 16, Low = 1), labels = c('High ability', 'Low ability')),
                      scale_linetype_manual(values = c(High = 'solid', Low = '42'), labels = c('High ability', 'Low ability')))
  shw <- melt(wg[, .(wedge, High = 100 * largeH, Low = 100 * largeL)], id.vars = 'wedge', variable.name = 'type')
  f4b <- marks(ggplot(shw, aes(wedge, value, colour = type, linetype = type, shape = type)) +
    geom_line(linewidth = 0.7) + geom_point(size = 1, fill = 'white') + type_scales + xs + xl +
    labs(y = 'Employed at large workplaces (%)') + theme_paper() + theme(legend.key.width = unit(14, 'pt'))) + vlab(58)
  u <- melt(wg[, .(wedge, High = 100 * uH, Low = 100 * uL)], id.vars = 'wedge', variable.name = 'type')
  f4c <- marks(ggplot(u, aes(wedge, value, colour = type, linetype = type, shape = type)) +
    geom_line(linewidth = 0.7) + geom_point(size = 1, fill = 'white') + type_scales + xs + xl +
    labs(y = 'Unemployment rate (%)') + theme_paper() + theme(legend.key.width = unit(14, 'pt')))
  leg <- get_legend(f4b)
  top_room <- theme(legend.position = 'none', plot.margin = margin(14, 6, 2, 2))
  row <- plot_grid(f4b + top_room, f4c + top_room, nrow = 1, align = 'h', axis = 'tb', labels = c('(a)', '(b)'),
                   label_fontfamily = font, label_fontface = 'plain', label_size = 9, hjust = 0, label_x = 0.01)
  save(plot_grid(leg, row, ncol = 1, rel_heights = c(0.08, 1)), 'fig4_counterfactual', 6.5, 2.8)

  # Figure B1: screening error from zero to its calibrated value, other parameters fixed
  ep <- fread(file.path(md, 'fig_eps.csv'))
  band <- function(lo, hi) annotate('rect', xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi, fill = col_high, alpha = 0.10)
  xe <- scale_x_continuous(breaks = seq(0, 0.4, 0.1)); xel <- labs(x = expression('Screening error ' * epsilon))
  calv <- geom_vline(xintercept = max(ep$eps), colour = ink2, linewidth = 0.3)
  dlab <- function(y) annotate('text', x = 0.005, y = y, label = 'Data 95% CI', family = font, size = 2.3, colour = col_high, hjust = 0, vjust = 1)
  fca <- ggplot(ep, aes(eps, 100 * LargeGap)) + band(gapL[2], gapL[3]) + calv + dlab(13.8) +
    geom_line(colour = ink, linewidth = 0.7) + xe + xel + scale_y_continuous(limits = c(0, 15)) + labs(y = 'Sorting gap (pp)') + theme_paper()
  fcb <- ggplot(ep, aes(eps, EEGap)) + band(eeg[2], eeg[3]) + calv + dlab(0.0118) + geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
    geom_line(colour = ink, linewidth = 0.7) + xe + xel + scale_y_continuous(limits = c(-0.008, 0.012)) +
    labs(y = 'Direct moves per year, high minus low') + theme_paper()
  fcc <- ggplot(ep, aes(eps, EULargeRatio)) + band(exitL[1], exitL[2]) + calv + dlab(1.63) +
    geom_line(colour = ink, linewidth = 0.7) + xe + xel + scale_y_continuous(limits = c(0.9, 1.7)) +
    labs(y = 'Exit to unemployment, large, low/high') + theme_paper()
  save(panel(fca, fcb, fcc), 'figC_screening', 6.5, 2.5)
})


# ============================================================================================
# 6. Every number typed into the paper, checked against the results
# ============================================================================================
# Model numbers enter the paper through the macros in model/numbers.tex. The numbers below are
# typed into Paper_Final.tex; a row passes when the result, rounded as printed, equals it.
step('6. Checks')
macro_lines <- readLines(file.path(out, 'model', 'numbers.tex')); macro_lines <- macro_lines[grepl('^\\\\newcommand', macro_lines)]
macros <- setNames(as.numeric(gsub('\\$-\\$', '-', sub('.*\\}\\{(.*)\\}$', '\\1', macro_lines))),
                   sub('^\\\\newcommand\\{\\\\([A-Za-z]+)\\}.*', '\\1', macro_lines))
model_points <- fromJSON(file.path(out, 'model', 'fig_points.json'))
t1 <- function(outcome, column) table1[Outcome == outcome][[column]]
gaps <- function(key, column) sorting_gaps[Key == key][[column]]
tr <- function(quantity, column = 'Estimate') transitions[Grouping == 'Earnings-capacity quartiles' & Quantity == quantity][[column]]
hz <- function(sample, split, event, column = 'Estimate') hazards[Sample == sample & Split == split & Event == event][[column]]
fl <- function(key, column = 'Data') flows[Key == key][[column]]
claim <- function(where, what, printed, source, digits) data.table(where, what, printed, source, digits)
claims <- rbind(
  claim('Introduction, Table 2', 'Sorting gap at large workplaces (pp)', 11.5, 100 * gaps('LargeGap', 'Data'), 1),
  claim('Findings', 'Effect of Q on large-workplace share (pp)', 3.2, t1('large', 'Estimate'), 1),
  claim('Findings', "Effect of Q on new employer's size (log points)", 0.17, t1('logs', 'Estimate'), 2),
  claim('Findings', 'Average rate of direct employer change', 0.076, fl('EE'), 3),
  claim('Table 1 (1)', 'Log wage at new employer', 0.295, t1('lw', 'Estimate'), 3),
  claim('Table 1 (1)', '  lower bound', 0.270, t1('lw', 'Lower'), 3),
  claim('Table 1 (1)', '  upper bound', 0.325, t1('lw', 'Upper'), 3),
  claim('Table 1 (1)', '  R2', 0.508, t1('lw', 'Fit'), 3),
  claim('Table 1 (1)', '  observations', 2545, t1('lw', 'Observations'), 0),
  claim('Table 1 (2)', 'Workplace >= 100 (pp)', 3.156, t1('large', 'Estimate'), 3),
  claim('Table 1 (2)', '  lower bound', 1.849, t1('large', 'Lower'), 3),
  claim('Table 1 (2)', '  upper bound', 4.575, t1('large', 'Upper'), 3),
  claim('Table 1 (2)', '  pseudo-R2', 0.247, t1('large', 'Fit'), 3),
  claim('Table 1 (2)', '  observations', 14148, t1('large', 'Observations'), 0),
  claim('Table 1 (2)', '  workers', 4588, t1('large', 'Workers'), 0),
  claim('Table 1 (3)', 'Log size of new employer', 0.171, t1('logs', 'Estimate'), 3),
  claim('Table 1 (3)', '  lower bound', 0.079, t1('logs', 'Lower'), 3),
  claim('Table 1 (3)', '  upper bound', 0.267, t1('logs', 'Upper'), 3),
  claim('Table 1 (3)', '  R2', 0.126, t1('logs', 'Fit'), 3),
  claim('Table 2 A', 'Share at workplaces >= 100, lower (pp)', 9.0, 100 * gaps('LargeGap', 'Lower'), 1),
  claim('Table 2 A', 'Share at workplaces >= 100, upper (pp)', 14.0, 100 * gaps('LargeGap', 'Upper'), 1),
  claim('Table 2 A', 'Log workplace size', 0.588, gaps('LogSizeGap', 'Data'), 3),
  claim('Table 2 A', '  lower bound', 0.482, gaps('LogSizeGap', 'Lower'), 3),
  claim('Table 2 A', '  upper bound', 0.695, gaps('LogSizeGap', 'Upper'), 3),
  claim('Table 2 B', 'Employer-change gap (macro DataEEGap)', macros[['DataEEGap']], ee_gap$EEGap, 4),
  claim('Table 2 B', '  workers', 3774, ee_gap$Workers, 0),
  claim('Table 2 C', 'Long-run large share, top minus bottom', 0.079, tr('Gap'), 3),
  claim('Table 2 C', '  lower bound', 0.013, tr('Gap', 'Lower'), 3),
  claim('Table 2 C', '  upper bound', 0.151, tr('Gap', 'Upper'), 3),
  claim('Table 2 C', 'Large to nonemployment, bottom quartile', 0.077, tr('LU_Q1'), 3),
  claim('Table 2 C', 'Large to nonemployment, top quartile', 0.048, tr('LU_Q4'), 3),
  claim('Table 2 C', 'Small to nonemployment, bottom quartile', 0.088, tr('SU_Q1'), 3),
  claim('Table 2 C', 'Small to nonemployment, top quartile', 0.092, tr('SU_Q4'), 3),
  claim('Table 2 C', 'Small to large employer, bottom quartile', 0.051, tr('SL_Q1'), 3),
  claim('Table 2 C', 'Small to large employer, top quartile', 0.059, tr('SL_Q4'), 3),
  claim('Findings', 'Large to small employer, bottom quartile (%)', 7.5, 100 * tr('LS_Q1'), 1),
  claim('Findings', 'Large to small employer, top quartile (%)', 7.1, 100 * tr('LS_Q4'), 1),
  claim('Findings footnote', 'Share removed by exit rates (%)', 65, 100 * tr('Share_L_row'), 0),
  claim('Findings footnote', '  lower bound (%)', 12, 100 * tr('Share_L_row', 'Lower'), 0),
  claim('Findings footnote', '  upper bound (%)', 245, 100 * tr('Share_L_row', 'Upper'), 0),
  claim('Discussion of size', 'Wage premium at large workplaces (log points)', 0.17, gaps('WagePremium', 'Data'), 2),
  claim('Table 3', 'Job finding per year', 1.80, fl('UE'), 2),
  claim('Table 3', '  lower bound', 1.66, fl('UE', 'Lower'), 2),
  claim('Table 3', '  upper bound', 1.93, fl('UE', 'Upper'), 2),
  claim('Table 3', 'Exit to unemployment per year', 0.0569, fl('EU'), 4),
  claim('Table 3', '  lower bound', 0.0525, fl('EU', 'Lower'), 4),
  claim('Table 3', '  upper bound', 0.0614, fl('EU', 'Upper'), 4),
  claim('Table 3', 'Direct employer changes per year', 0.0764, fl('EE'), 4),
  claim('Table 3', '  lower bound', 0.0724, fl('EE', 'Lower'), 4),
  claim('Table 3', '  upper bound', 0.0810, fl('EE', 'Upper'), 4),
  claim('Table 3', 'Exit ratio low/high, lower bound', 1.02, 1 / hz('Large', 'Q median', 'EU', 'ClusterUpper'), 2),
  claim('Table 3', 'Exit ratio low/high, upper bound', 1.64, 1 / hz('Large', 'Q median', 'EU', 'ClusterLower'), 2),
  claim('Calibration footnote', 'Complementary production, employer-change gap', 0.012, alternatives[grepl('complementary', Model), EEGap], 3),
  claim('Calibration footnote', 'Unequal offer access, employer-change gradient', 0.023, offer_access$EEGradient, 3),
  claim('Appendix B', 'Large-workplace cutoff rank q_l', 0.716, model_points$large_cut, 3),
  claim('Appendix B', 'Bootstrap re-estimating Q, lower', 0.58, hz('Large', 'Q median', 'EU', 'BootLower'), 2),
  claim('Appendix B', 'Bootstrap re-estimating Q, upper', 1.01, hz('Large', 'Q median', 'EU', 'BootUpper'), 2),
  claim('Appendix B', 'Continuous Q, log hazard ratio', -0.30, separation_continuous$Estimate, 2),
  claim('Appendix B', '  lower bound', -0.46, separation_continuous$BootLower, 2),
  claim('Appendix B', '  upper bound', -0.15, separation_continuous$BootUpper, 2),
  claim('Contribution', 'Sorting gap before compression rises (pp)', 11.5, macros[['CfBaseGap']], 1),
  claim('Contribution', 'Sorting gap after 50% more compression (pp)', 16.1, macros[['CfOneHalfGap']], 1),
  claim('Contribution', 'Low-ability unemployment before (%)', 3.24, macros[['CfBaseuL']], 2),
  claim('Contribution', 'Low-ability unemployment after (%)', 3.42, macros[['CfOneHalfuL']], 2)
)
claims[, rounded := round(source, digits)][, matches := abs(rounded - printed) < 1e-9]
fwrite(claims, file.path(out, 'checks.csv'))
# Every model macro the paper uses must be defined in numbers.tex.
paper <- readLines('Paper_Final.tex'); body <- paper[seq(grep('^\\\\begin\\{document\\}', paper), length(paper))]
used <- sub('^\\\\', '', unique(unlist(regmatches(body, gregexpr('\\\\[A-Z][A-Za-z]+', body)))))
undefined <- setdiff(used[grepl('^(Par|Fit|Data|Val|HR|Cf|Dec|Sens|Perf|Eps|Audit|Size|Drift)', used)], names(macros))
cat(sum(claims$matches), 'of', nrow(claims), 'typed numbers match;', length(undefined), 'undefined model macros\n')
if (!all(claims$matches) || length(undefined)) {
  print(claims[matches == FALSE]); print(undefined)
  stop('Some numbers in the paper do not match the results; see output/paper_final/checks.csv.')
}


# ============================================================================================
# 7. Paper
# ============================================================================================
step('7. Compiling Paper_Final.tex')
status <- system2('latexmk', c('-pdf', '-interaction=nonstopmode', '-g', 'Paper_Final.tex'), stdout = FALSE, stderr = FALSE)
log <- readLines('Paper_Final.log', warn = FALSE)
if (!identical(status, 0L) || any(grepl('undefined|^!', log))) stop('Paper_Final.tex did not compile cleanly; see Paper_Final.log.')
step('Done in', round(as.numeric(difftime(Sys.time(), started, units = 'mins'))), 'minutes')
writeLines(capture.output(sessionInfo()), file.path(out, 'session_info.txt'))
