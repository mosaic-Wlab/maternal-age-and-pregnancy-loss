library(data.table)
library("dplyr")


d= fread(snakemake@input[[1]]) #d= fread('/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/QIVF/SOS_IMPORTFIL_FINAL_230613.txt')



# Reformatting data

d$Resultmiscarriagedate= as.Date(d$Resultmiscarriagedate)
d$Resultdeliverydate= as.Date(d$Resultdeliverydate)

d = d %>%
  mutate(
    row_id = row_number(),
    Etdate = as.Date(Etdate),
    Cyclestartdate = as.Date(Cyclestartdate),
    index_date = coalesce(Etdate, Cyclestartdate)
  )


stopifnot(!anyNA(d$index_date))

d$year_transfer= as.numeric(format(as.Date(d$Etdate, format="%Y-%m-%d"),"%Y"))
d$year_cycle= as.numeric(format(as.Date(d$Cyclestartdate, format="%Y-%m-%d"),"%Y"))
#d= filter(d, year_transfer>= 2018)
# Formatting data from MBR
d$year_transfer_c= d$year_transfer - 2014
d$year_cycle_c= d$year_cycle - 2014

mbr= fread(snakemake@input[[2]]) #mbr= fread('/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/Medicinska_Födelseregistret/UT_R_MFR_14517_2022.txt')


mbr= select(mbr, mlopnr, blopnr, MFODDAT, BFODDAT, PARITET, TIDSPOAB, TIDDODF) # Think about what to do with parity, etc

mbr$MFODDAT= as.Date(as.character(mbr$MFODDAT), format= "%Y%m%d")
mbr$BFODDAT= as.Date(as.character(mbr$BFODDAT), format= "%Y%m%d")

# For each individual we want to get their birth date

# We can do much more to clean MFODDAT/ BFODDAT

yob_m= select(mbr, mlopnr, MFODDAT) %>% filter(!is.na(MFODDAT)) %>% filter(!duplicated(mlopnr))

yob_b= select(mbr, blopnr, BFODDAT) %>% filter(!is.na(BFODDAT)) %>% filter(!duplicated(blopnr))

names(yob_m)= c('lopnr', 'FODDAT')
names(yob_b)= c('lopnr', 'FODDAT')

#yob= bind_rows(yob_m, yob_b)
yob= yob_b
yob= filter(yob, !duplicated(lopnr))

d= left_join(d, yob, by= c('lopnr'))
d$maternal_age= as.numeric(difftime(d$Cyclestartdate, d$FODDAT, units= 'weeks'))/52.25

ninitial = nrow(d)

print(paste("Initial sample size is:", ninitial ))
d = filter(d,  !is.na(maternal_age))
n_mat_age= ninitial - nrow(d)

print(paste('Number of missing maternal age excluded', n_mat_age))

################################################## Defining events, censoring and time-to-miscarriage
# Exclusion of implantation failure and biochemical pregnancy should be done downstream

# Clinical miscarriage (this includes some miscarriages occuring < gestational 6 weeks)
# All other losses are censored (implantation failure, biochemical pregnancies and abortions after gw 22)

d$clin_misc= with(d, ifelse(Resultfetus1 %in% c('Spontan abort vecka 13+0 \x96 21+6', 'Spontan abort fore 13 veckor'), 1, 0))

# Miscarriage (includes both miscarriages < 6 gw and biochemical pregnancies)
# All implantation failure and losses > 22gw are censored

d$misc= with(d, ifelse(Resultfetus1 %in% c('Spontan abort vecka 13+0 \x96 21+6', 'Spontan abort fore 13 veckor',
                                           'Biokemisk graviditet'), 1, 0))

# clinical pregnancy loss (as Clinical miscarriage, but includes all losses during pregnancy)
# All implantation failure and biochemical pregnancies are censored

d$clin_loss= with(d, ifelse(Resultfetus1 %in% c('Spontan abort vecka 13+0 \x96 21+6', 'Spontan abort fore 13 veckor',
                                                'Dodfott barn vecka 22+0 \x96 27+6', 'Dodfott barn vecka 28+0 eller mer'),
                            1, 0))
# all pregnancy losses (as Miscarriage, but includes all losses during pregnancy)
# Only implantation failures are censored

d$all_loss= with(d, ifelse(Resultfetus1 %in% c('Biokemisk graviditet',
                                               'Spontan abort vecka 13+0 \x96 21+6', 'Spontan abort fore 13 veckor',
                                               'Dodfott barn vecka 22+0 \x96 27+6', 'Dodfott barn vecka 28+0 eller mer'),
                           1, 0))

# Gestational duration --- Beware that it includes clinical pregnancies < 6 gestational weeks

d$misc= d$all_loss

d$gest_duration= ifelse(d$all_loss== 0, d$Resultdeliverydate - d$Etdate + d$Incubationdays,
                        ifelse(d$all_loss== 1 & !is.na(d$Resultmiscarriagedate), d$Resultmiscarriagedate - d$Etdate +
                                 d$Incubationdays,
                               ifelse(!is.na(d$Incubationdays), d$Incubationdays, NA)))
d$gest_duration= ifelse(is.na(d$gest_duration) & d$misc == 1, d$Resultmiscarriagedate - d$Cyclestartdate, ifelse(is.na(d$gest_duration) & d$misc != 1, d$Resultdeliverydate - d$Cyclestartdate, d$gest_duration))
d$misc= d$all_loss
# Remove gestational duration values that do not correspond to the result of the fetus

d= mutate(d, gest_duration= ifelse(gest_duration < 16 | gest_duration > 308 | (Resultfetus1 == 'Levande fott barn' & gest_duration < 154) | (Resultfetus1 == '' & gest_duration > 7) | (Resultfetus1 == 'Biokemisk graviditet' & gest_duration < 10) | ((!is.na(Resultmiscarriagedate) & !is.na(Resultdeliverydate)) & (Resultmiscarriagedate != Resultdeliverydate)), NA, gest_duration))

d$gest_duration2= with(d, ifelse(is.na(gest_duration), NA,
                                 ifelse(gest_duration < 154, gest_duration, 154)))


ICD_COL_NAMES=c("DIA1","DIA2","DIA3","DIA4","DIA5","DIA6","DIA7","DIA8","DIA9","DIA10","DIA11","DIA12","DIA13","DIA14","DIA15","DIA16","DIA17","DIA18","DIA19","DIA20","DIA21","DIA22","DIA23","DIA24","DIA25","DIA26","DIA27","DIA28","DIA29","DIA30")

outpatient= fread(snakemake@input[[3]])


outpatient= select(outpatient, lopnr, AR, all_of(ICD_COL_NAMES))
INFERTILITY_CODES=c('N97','N970','N971','N972','N973','N978','N979')

MALE_INFERTILITY_CODES=c('N974')
outpatient= mutate(outpatient, male_infertility= case_when((if_any(ICD_COL_NAMES, ~ . %in% MALE_INFERTILITY_CODES)) ~ TRUE, TRUE ~ FALSE), female_infertility=  case_when((if_any(ICD_COL_NAMES, ~ . %in% INFERTILITY_CODES)) ~ TRUE, TRUE ~ FALSE))

female_infer= unique(filter(outpatient, female_infertility) %>% pull(lopnr))
male_infer= unique(filter(outpatient, male_infertility) %>% pull(lopnr))

d$male_infer= with(d, ifelse(lopnr %in% male_infer, 1, 0))
d$female_infer= with(d, ifelse(lopnr %in% female_infer, 1, 0))

############################## Inclusions / exclusions #########################
# keep singletons, exclude legal abortions, ongoing pregnancy, unkown status of fetus, ectopic pregnancies and missing transfer date
# Exclusion of implantation failure and biochemical pregnancy should be done downstream
#ninitial= nrow(d)

n_missing= ninitial - n_mat_age - nrow(d)
d= filter(d, Resultfetus2== '', Resultfetus3== '')
n_twins= ninitial - n_mat_age - n_missing - nrow(d)

d= filter(d, Resultfetus1!= 'Legal abort')

n_abort= ninitial - n_mat_age - n_missing - n_twins - nrow(d)

d= filter(d, Resultfetus1 != 'Ektopisk graviditet')

n_ectopic= ninitial - n_mat_age - n_missing - n_twins - n_abort - nrow(d)

d= filter(d, Resultfetus1 != 'Pagaende viabel graviditet', Resultfetus1 != 'Okand')

n_other= ninitial - n_mat_age - n_missing - n_twins - n_abort - n_ectopic - nrow(d)

n_year= ninitial - n_mat_age - n_missing - n_twins - n_abort - n_ectopic - n_other - nrow(d)

n_incubation= ninitial - n_mat_age - n_missing - n_twins - n_abort - n_ectopic - n_other - n_year - nrow(d)

##################################################
# Previous miscarriages
##################################################
n_before = nrow(d)

recurrent= fread(snakemake@input[[4]])#fread('results/main_data/recurrent-multiple-loss.txt')

recurrent = recurrent %>%
  mutate(
    date = as.Date(date)
  ) %>%
  filter(!is.na(lopnr), !is.na(date))

# Match previous miscarriage history
previous_misc = d %>%
  select(row_id, lopnr, index_date) %>%
  left_join(
    recurrent,
    by = "lopnr",
    relationship = "many-to-many"
  ) %>%
  filter(is.na(date) | date < index_date) %>%
  group_by(row_id) %>%
  arrange(desc(date), .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  select(row_id, prev_misc)

# Merge into original dataset
d = d %>%
  left_join(
    previous_misc,
    by = "row_id",
    relationship = "one-to-one"
  ) %>%
  mutate(
    prev_misc = coalesce(prev_misc, 0)
  )

stopifnot(nrow(d) == n_before)
stopifnot(!anyDuplicated(d$row_id))

##################################################
# Add previous live births
##################################################
mbr= fread(snakemake@input[[2]])

mbr = mbr %>%
  mutate(
    BFODDAT = as.Date(
      as.character(BFODDAT),
      format = "%Y%m%d"
    )
  ) %>%
  filter(
    is.na(DODFOD),
    !is.na(blopnr),
    !is.na(mlopnr),
    !is.na(BFODDAT)
  ) %>%
  select(mlopnr, blopnr, BFODDAT)

# Count previous liveborn children
previous_births = d %>%
  select(row_id, lopnr, index_date) %>%
  left_join(
    mbr,
    by = c("lopnr" = "mlopnr"),
    relationship = "many-to-many"
  ) %>%
  group_by(row_id) %>%
  summarise(
    liveborn = sum(
      !is.na(BFODDAT) & BFODDAT < first(index_date)
    ),
    .groups = "drop"
  )

# Merge into original dataset
d = d %>%
  left_join(
    previous_births,
    by = "row_id",
    relationship = "one-to-one"
  ) %>%
  mutate(
    liveborn = coalesce(liveborn, 0L)
  )

stopifnot(nrow(d) == n_before)
stopifnot(!anyDuplicated(d$row_id))

########################### Define maternal age

d$maternal_age= as.numeric(difftime(d$Cyclestartdate, d$FODDAT, units= 'weeks'))/52.25
d$maternal_age_c= d$maternal_age - 30
#d= group_by(d, lopnr, Etdate) %>% filter(row_number()== 1)

df= filter(d, Oocytowndonated=='Egna', !is.na(Etdate))
d_donated= filter(d, Oocytowndonated=='Donerade', !is.na(Etdate))
d_AID= filter(d, Treatmenttypeplanned== 'AID')

df$maternal_tertiles= ntile(df$maternal_age, 3)
d_donated$maternal_tertiles= ntile(d_donated$maternal_age, 3)
d_AID$maternal_tertiles= ntile(d_AID$maternal_age, 3)

d = filter(d,  !is.na(maternal_age))

n_mat_age= ninitial - n_missing - n_twins - n_abort - n_ectopic - n_other - n_year - n_incubation - nrow(d)

print(paste('Number of missing maternal ages', n_mat_age))
d = filter(d,  !is.na(prev_misc))

n_prev_misc= ninitial  - n_missing - n_twins - n_abort - n_ectopic - n_other - n_year - n_incubation - n_mat_age - nrow(d)

print(paste('Number of missing previous history missing', n_prev_misc))

fwrite(df, snakemake@output[[1]], sep= '\t')
fwrite(d_donated, snakemake@output[[2]], sep= '\t')
fwrite(d, snakemake@output[[3]], sep ='\t')
fwrite(d_AID, snakemake@output[[4]], sep= '\t')
