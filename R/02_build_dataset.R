################################################################################
## 02_build_dataset.R  [AUTHORS ONLY]
## Assemble the cleaned sources into ONE analysis-ready table (one row per
## AVONET species) and write it to data-derived/analysis_data.csv.
##
## AVONET is the base (all species); the Lislevand block (size dimorphism,
## display agility) is left-joined and flagged with `lislevand`. Downstream,
## 03_load_dataset.R reconstructs the two analysis backbones:
##   avo_base = all species
##   merged   = subset where lislevand == TRUE
## Requires 00_setup.R and 01_load_raw.R.
################################################################################

stopifnot(exists("lis"), exists("avo"), exists("blio"),
          exists("dale"), exists("spur_sp"), exists("marc_sp"), exists("barber"),
          exists("allo"), exists("uvdi"), exists("sexrole"))

## --- 2a. base = every AVONET species + taxonomy/tree and whole-clade sources --
analysis <- avo %>%
  transmute(
    key, scientific = sci_avo,
    order = order_avo, family = family_avo,
    primary_lifestyle, mass_avonet = avo_mass, hwi
  ) %>%
  left_join(blio %>% select(key_blio, tip_label), by = c("key" = "key_blio")) %>%
  left_join(dale %>% select(tip_label, male_plumage, female_plumage, dichromatism),
            by = "tip_label") %>%
  left_join(spur_sp %>% select(key, spur_hi), by = "key") %>%
  left_join(marc_sp %>% select(key, marc_system), by = "key") %>%
  left_join(barber %>% select(key, barber_ss), by = "key") %>%
  left_join(allo %>% select(key, allopreen), by = "key") %>%
  left_join(uvdi %>% select(key, uv_cd), by = "key") %>%
  left_join(sexrole %>% select(key, care_cont, dichro_sr), by = "key")

## --- 2b. left-join the Lislevand block (subset of species) -------------------
lis_block <- lis %>%
  transmute(
    key, display_num = as.numeric(display),
    m_mass, f_mass, m_wing, f_wing, m_tarsus, f_tarsus,
    m_tail, f_tail, m_bill, f_bill,
    lislevand = TRUE
  )
analysis <- analysis %>% left_join(lis_block, by = "key")

## --- 2c. derive all analysis variables --------------------------------------
analysis <- analysis %>%
  mutate(
    lislevand = coalesce(lislevand, FALSE),

    ## dimensionality proxy from AVONET primary (foraging) lifestyle.
    ## Aquatic and Generalist species are excluded from the 2D/3D contrast
    ## (see Methods).
    dim_proxy = case_when(
      primary_lifestyle %in% c("Aerial", "Insessorial") ~ "more_3D",
      primary_lifestyle == "Terrestrial"                ~ "more_2D",
      primary_lifestyle == "Aquatic"                    ~ "aquatic",
      primary_lifestyle == "Generalist"                 ~ "generalist",
      TRUE ~ NA_character_),
    ## focal contrast (character here; factored in 03_load_dataset.R)
    dim_bin = case_when(dim_proxy == "more_3D" ~ "3D",
                        dim_proxy == "more_2D" ~ "2D",
                        TRUE ~ NA_character_),

    ## sexual size dimorphism = ln(male/female), trait by trait
    ssd_mass   = ifelse(m_mass   > 0 & f_mass   > 0, log(m_mass   / f_mass),   NA_real_),
    ssd_tarsus = ifelse(m_tarsus > 0 & f_tarsus > 0, log(m_tarsus / f_tarsus), NA_real_),
    ssd_wing   = ifelse(m_wing   > 0 & f_wing   > 0, log(m_wing   / f_wing),   NA_real_),
    ssd_tail   = ifelse(m_tail   > 0 & f_tail   > 0, log(m_tail   / f_tail),   NA_real_),
    ssd_bill   = ifelse(m_bill   > 0 & f_bill   > 0, log(m_bill   / f_bill),   NA_real_),

    ## mean body mass (Lislevand M/F; fallback to AVONET) for the body-size
    ## (Rensch's rule) control
    body_mass_mean = case_when(
      m_mass > 0 & f_mass > 0 ~ (m_mass + f_mass) / 2,
      m_mass > 0             ~ m_mass,
      f_mass > 0             ~ f_mass,
      !is.na(mass_avonet)    ~ mass_avonet,
      TRUE                   ~ NA_real_),
    body_size_log = ifelse(body_mass_mean > 0, log(body_mass_mean), NA_real_),

    ## Barber mating-system contrasts, monogamy-referenced (scores 0-1 = monogamy):
    ##   strong polygamy (2-3) vs monogamy ; lek (4) vs monogamy.
    ## 'Strong polygamy' is general polygamy, not specifically resource-defence.
    barber_poly = case_when(barber_ss %in% c(2L, 3L) ~ 1L,
                            barber_ss %in% c(0L, 1L) ~ 0L,
                            TRUE ~ NA_integer_),
    barber_lek  = case_when(barber_ss == 4L          ~ 1L,
                            barber_ss %in% c(0L, 1L) ~ 0L,
                            TRUE ~ NA_integer_)
  )

## --- 2d. keep the columns used by the analyses (drop raw M/F, mass_avonet) ---
analysis <- analysis %>%
  select(
    ## identifiers
    key, tip_label, scientific, order, family,
    ## predictor
    primary_lifestyle, dim_proxy, dim_bin,
    ## whole-clade variables (avo_base analyses)
    hwi, dichromatism, male_plumage, female_plumage,
    spur_hi, marc_system,
    barber_ss, barber_poly, barber_lek,
    allopreen, uv_cd, care_cont, dichro_sr,
    ## Lislevand block (merged analyses)
    lislevand, display_num,
    ssd_mass, ssd_tarsus, ssd_wing, ssd_tail, ssd_bill,
    body_mass_mean, body_size_log
  )

## --- 2e. write the shared dataset -------------------------------------------
write_csv(analysis, path_analysis_data)
cat("\nShared dataset written:", path_analysis_data,
    "\n  ", nrow(analysis), "species x", ncol(analysis), "columns\n")

## --- 2f. coverage summary ----------------------------------------------------
cat(sprintf("  with tip_label    : %d\n", sum(!is.na(analysis$tip_label))))
cat(sprintf("  lislevand == TRUE : %d\n", sum(analysis$lislevand)))

## sign check of the care index: female-only care (Trochilidae) should sit at
## the positive end, male-biased care (Jacanidae, Rheidae) at the negative end
analysis %>%
  filter(family %in% c("Trochilidae", "Jacanidae", "Rheidae")) %>%
  group_by(family) %>%
  summarise(care_median = round(median(care_cont, na.rm = TRUE), 3),
            n = sum(!is.na(care_cont)), .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\n02_build_dataset.R done.\n")
