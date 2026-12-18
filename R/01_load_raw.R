################################################################################
## 01_load_raw.R  [AUTHORS ONLY]
## Load and clean the raw sources into tidy in-memory tables:
##   lis      Lislevand et al. 2007      : SSD, display agility
##   avo      AVONET / BirdTree          : primary lifestyle (2D/3D proxy), HWI, mass
##   blio     BLIOCPhyloMasterTax        : taxonomy <-> tree tip labels
##   dale     Dale et al. 2015           : male/female plumage scores (dichromatism)
##   spur_sp  Menezes & Palaoro 2022     : bony-spur presence
##   marc_sp  Marcondes & Douvas 2024    : mating system (M / P / L)
##   barber   Barber et al. 2024         : sexual-selection intensity
##   allo     Kenny et al. 2017          : allopreening
##   uvdi     Villar et al. 2025         : UV-inclusive colour discriminability
##   sexrole  Gonzalez-Voyer et al. 2022 : parental care, broad plumage dimorphism
## No joins and no derived variables here -- that is 02_build_dataset.R.
## Requires 00_setup.R (paths, clean_binom, get_col).
################################################################################

## --- 1a. Lislevand 2007 (tab-delimited, NA coded as -999) --------------------
lis <- read_tsv(path_lislevand,
                na = c("", "NA", "-999", "-999.0"),
                show_col_types = FALSE) %>%
  clean_names() %>%
  transmute(
    sci_lis       = species_name,                 # binomial (Monroe & Sibley 1997)
    display       = as.integer(display),          # 1..5 display agility
    ## sex-specific measures for the SSD ratios
    m_mass   = suppressWarnings(as.numeric(m_mass)),
    f_mass   = suppressWarnings(as.numeric(f_mass)),
    m_wing   = suppressWarnings(as.numeric(m_wing)),
    f_wing   = suppressWarnings(as.numeric(f_wing)),
    m_tarsus = suppressWarnings(as.numeric(m_tarsus)),
    f_tarsus = suppressWarnings(as.numeric(f_tarsus)),
    m_tail   = suppressWarnings(as.numeric(m_tail)),
    f_tail   = suppressWarnings(as.numeric(f_tail)),
    m_bill   = suppressWarnings(as.numeric(m_bill)),
    f_bill   = suppressWarnings(as.numeric(f_bill))
  ) %>%
  ## any residual negatives in the morphological measures -> NA
  mutate(across(c(starts_with("m_"), starts_with("f_")),
                ~ ifelse(. < 0, NA_real_, .))) %>%
  mutate(key = clean_binom(sci_lis)) %>%
  filter(!is.na(key), key != "") %>%
  distinct(key, .keep_all = TRUE)

cat("Lislevand:", nrow(lis), "binomials;",
    sum(!is.na(lis$display)), "with display agility\n")

## --- 1b. AVONET / BirdTree (robust column detection) -------------------------
avo_raw <- read_excel(path_avonet, sheet = avonet_sheet) %>% clean_names()

c_sp   <- get_col(avo_raw, "^species")    # species3
c_fam  <- get_col(avo_raw, "^family")
c_ord  <- get_col(avo_raw, "^order")
c_life <- get_col(avo_raw, "lifestyle")   # primary_lifestyle
c_mass <- get_col(avo_raw, "^mass$")
c_hwi  <- get_col(avo_raw, "hand.?wing")  # hand_wing_index
stopifnot(!is.na(c_sp), !is.na(c_life))

avo <- avo_raw %>%
  transmute(
    sci_avo           = .data[[c_sp]],
    family_avo        = if (!is.na(c_fam))  .data[[c_fam]]  else NA,
    order_avo         = if (!is.na(c_ord))  .data[[c_ord]]  else NA,
    primary_lifestyle = .data[[c_life]],
    avo_mass          = if (!is.na(c_mass)) as.numeric(.data[[c_mass]]) else NA_real_,
    hwi               = if (!is.na(c_hwi))  as.numeric(.data[[c_hwi]])  else NA_real_
  ) %>%
  mutate(key = clean_binom(sci_avo)) %>%
  filter(!is.na(key), key != "") %>%
  distinct(key, .keep_all = TRUE)

cat("AVONET:", nrow(avo), "binomials;",
    sum(!is.na(avo$hwi)), "with hand-wing index\n")

## --- 1c. BLIOCPhyloMasterTax (taxonomy <-> tree tip labels) ------------------
blio <- read_csv(path_blio, show_col_types = FALSE) %>%
  clean_names() %>%
  transmute(
    key_blio  = clean_binom(scientific),
    tip_label = tip_label     # "Genus_species" (matches the tree tips)
  )
cat("BLIOCPhyloMasterTax:", nrow(blio), "species\n")

## --- 1d. Dale 2015 (plumage scores; male/female kept for the M/F split) ------
dale <- read_csv(path_dale, show_col_types = FALSE) %>%
  clean_names() %>%
  transmute(
    tip_label      = tip_label,   # already "Genus_species"
    male_plumage   = male_plumage_score,
    female_plumage = female_plumage_score,
    dichromatism   = male_plumage_score - female_plumage_score
  ) %>%
  filter(!is.na(dichromatism), !is.na(tip_label)) %>%
  distinct(tip_label, .keep_all = TRUE)
cat("Dale:", nrow(dale), "species\n")

## --- 1e. Menezes & Palaoro 2022 (bony-spur presence) ------------------------
## High-confidence presence only.
if (!file.exists(path_spur))
  stop("Spur file not found: ", path_spur)
spur_sp <- read_csv(path_spur, show_col_types = FALSE) %>%
  clean_names() %>%
  transmute(
    key     = clean_binom(scientific),
    spur_hi = as.integer(any_spur_presence_high_conf)
  ) %>%
  filter(!is.na(key)) %>%
  distinct(key, .keep_all = TRUE)
cat("Spurs:", nrow(spur_sp), "species (",
    sum(spur_sp$spur_hi == 1, na.rm = TRUE), "with a spur )\n")

## --- 1f. Marcondes & Douvas 2024 (independent mating-system source) ----------
## Coding on the pair bond: M = monogamy, P = resource-defence polygamy,
## L = lekking; U / PU excluded (-> NA). The pairwise contrasts used in the
## models (P vs M, L vs M, L vs P) are derived in 03_load_dataset.R.
if (!file.exists(path_marcondes))
  stop("Marcondes file not found: ", path_marcondes)
marc_sp <- read_excel(path_marcondes, sheet = marcondes_sheet) %>%
  clean_names() %>%
  transmute(
    key         = clean_binom(species),
    ms_marc_raw = str_squish(as.character(mating_system))  # "M","P","L","U","PU"
  ) %>%
  filter(!is.na(key), key != "") %>%
  mutate(marc_system = case_when(ms_marc_raw %in% c("M", "P", "L") ~ ms_marc_raw,
                                 TRUE ~ NA_character_)) %>%
  distinct(key, .keep_all = TRUE)
cat("Marcondes:", nrow(marc_sp), "species | P =",
    sum(marc_sp$marc_system == "P", na.rm = TRUE), "| L =",
    sum(marc_sp$marc_system == "L", na.rm = TRUE), "\n")

## --- 1g. Barber et al. 2024 (sexual-selection intensity, BirdTree) -----------
## Sexual selection: ordinal 0 (strict monogamy) .. 4 (lekking / display posts),
##   inferred from mating system + EPP + OSR. Broad coverage (~all birds).
if (!file.exists(path_barber))
  stop("Barber file not found: ", path_barber)
barber <- read_excel(path_barber, sheet = barber_sheet) %>%
  clean_names() %>%
  transmute(
    key        = clean_binom(scientific_name_bird_tree),
    barber_ss  = suppressWarnings(as.integer(sexual_selection))   # 0..4 intensity
  ) %>%
  filter(!is.na(key), key != "") %>%
  distinct(key, .keep_all = TRUE)
cat("Barber:", nrow(barber), "species | with SS score:",
    sum(!is.na(barber$barber_ss)), "\n")

## --- 1h. Allopreening (Kenny et al. 2017) -------------------------------------
## allopreen (0/1): allopreening between pair members, a pair-bond signal.
if (!file.exists(path_allopreen)) stop("Allopreening file not found: ", path_allopreen)
allo_raw <- read_excel(path_allopreen, sheet = allopreen_sheet) %>% clean_names()
allo <- allo_raw %>%
  transmute(key       = clean_binom(.data[[get_col(allo_raw, "^species$")]]),
            allopreen = suppressWarnings(as.integer(.data[[get_col(allo_raw, "allopreen_pairs")]]))) %>%
  filter(!is.na(key), key != "") %>% distinct(key, .keep_all = TRUE)
cat("Allopreening:", nrow(allo), "species | allopreen=1:",
    sum(allo$allopreen == 1, na.rm = TRUE), "\n")

## --- 1i. UV-inclusive dichromatism (colour discriminability; Villar et al. 2025)
if (!file.exists(path_uvdichrom)) stop("UV dichromatism file not found: ", path_uvdichrom)
uv_raw <- read_excel(path_uvdichrom) %>% clean_names()
uvdi <- uv_raw %>%
  transmute(key   = clean_binom(.data[[get_col(uv_raw, "^species$")]]),
            uv_cd = suppressWarnings(as.numeric(.data[[get_col(uv_raw, "colour_discriminability_absolute")]]))) %>%
  filter(!is.na(key), key != "") %>% distinct(key, .keep_all = TRUE)
cat("UV dichromatism:", nrow(uvdi), "species | with CD:", sum(!is.na(uvdi$uv_cd)), "\n")

## --- 1j. Sex-role ecology (Gonzalez-Voyer et al. 2022): care + broad dichro ---
## care_cont : relative investment of the sexes in parental care, averaged over
##   8 care components, from -2 (male only) to +2 (female only).
## dichro_sr : plumage dimorphism score, near-complete coverage (all orders).
if (!file.exists(path_sexrole)) stop("Sex-role file not found: ", path_sexrole)
sr_raw <- read_excel(path_sexrole, sheet = sexrole_sheet) %>% clean_names()
sexrole <- sr_raw %>%
  transmute(key       = clean_binom(.data[[get_col(sr_raw, "^species$")]]),
            care_cont = suppressWarnings(as.numeric(.data[[get_col(sr_raw, "^care$")]])),
            dichro_sr = suppressWarnings(as.numeric(.data[[get_col(sr_raw, "^dichro$")]]))) %>%
  filter(!is.na(key), key != "") %>% distinct(key, .keep_all = TRUE)
cat("Sex-role ecology:", nrow(sexrole), "species | care:",
    sum(!is.na(sexrole$care_cont)), "| dichro:", sum(!is.na(sexrole$dichro_sr)), "\n")

cat("01_load_raw.R done.\n")

