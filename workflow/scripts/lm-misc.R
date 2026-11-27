library(data.table)
library(dplyr)
library(ggplot2)
library(survival)
library(ggsurvfit)
library(cowplot)
library(lmerTest)
library(lme4)

# Choose a random-intercept model only when the analysis data contain
# repeated observations per individual. Preserve model metadata for reporting.
fit_duration_model <- function(formula, data, force_lm = FALSE, group_var = "lopnr") {
  fixed_formula <- reformulas::nobars(formula)
  required <- unique(c(all.vars(fixed_formula), group_var))
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols)) stop("Missing model variables: ", paste(missing_cols, collapse = ", "))

  data <- as.data.frame(data)
  before <- nrow(data)
  complete <- stats::complete.cases(data[, required, drop = FALSE])
  data <- data[complete, , drop = FALSE]
  message("Duration model complete cases: ", nrow(data), "/", before,
          "; predictors: ", paste(required, collapse = ", "))
  n_obs <- nrow(data)
  n_ind <- dplyr::n_distinct(data[[group_var]])
  n_repeated <- sum(table(data[[group_var]]) > 1L)
  if (n_obs == 0L) {
  warning("Skipping duration model: no complete observations")
  return(NULL)
  }
  use_mixed <- !force_lm && n_obs > n_ind
  if (use_mixed) {
    model <- lmerTest::lmer(
      formula, data = data,
      control = lme4::lmerControl(
        optimizer = "bobyqa", optCtrl = list(maxfun = 100000)
      )
    )
  } else {
    model <- stats::lm(fixed_formula, data = data)
  }

  attr(model, "analysis_counts") <- list(
    observations = n_obs, individuals = n_ind,
    repeated_individuals = n_repeated,
    model_type = if (use_mixed) "lmer" else "lm"
  )
  message("Duration model: ", if (use_mixed) "lmer" else "lm",
          "; observations=", n_obs, "; individuals=", n_ind,
          "; repeated individuals=", n_repeated)
  if (use_mixed && lme4::isSingular(model)) {
    warning("Singular random-effects fit; review this subgroup model")
  }
  model
}

model_individuals <- function(model) {
  counts <- attr(model, "analysis_counts")
  if (is.null(counts)) stop("No individual-count metadata for this model")
  counts$individuals
}
sPBIYlGn= c("#FAE9A0FF", "#DBD797FF", "#BCC68DFF", "#9CB484FF", "#7DA37BFF", "#5E9171FF",
            "#3F7F68FF", "#1F6E5EFF", "#005C55FF")


#### This script has two sections. One where we estimate the effects of maternal age and amternal age tertiles on biochemical pregnancy loss (among all pregnancy losses), and the second where we estimate the effect of maternal age (and tertiles) on the duration of pregnancy losses.


d= fread(snakemake@input[[1]])

d$Resultfetus1= with(d, ifelse(Resultfetus1== 'Biokemisk graviditet', 'Biochemical loss',
  ifelse(Resultfetus1== 'Dodfott barn vecka 22+0 \x96 27+6', 'Fetal loss 22-28w',
    ifelse(Resultfetus1== 'Dodfott barn vecka 28+0 eller mer', 'Fetal loss >28w',
      ifelse(Resultfetus1== 'Levande fott barn', 'Liveborn',
        ifelse(Resultfetus1== 'Spontan abort fore 13 veckor', 'Fetal loss <13w',
          ifelse(Resultfetus1== '', 'Implantation failure', 'Fetal loss 13-22w')))))))

d$Resultfetus1= factor(d$Resultfetus1, levels= c('Implantation failure', 'Biochemical loss',
                                                 'Fetal loss <13w', 'Fetal loss 13-22w', 
                                                 'Fetal loss 22-28w', 'Fetal loss >28w', 
                                                 'Liveborn'))

df= filter(d, Resultfetus1 != 'Implantation failure', !is.na(maternal_age_c))
print(summary(df$gest_duration))
if (grepl('male-infertility', snakemake@output[[1]]) ){

df= filter(df, male_infer== 1 & female_infer== 0)

} else if (grepl('sperm-recipient', snakemake@output[[1]]) ){
df = filter(df, Spermowndonated== 'Donerade')

}

if (grepl('standard', snakemake@output[[1]])){

set.seed(1234)

df = df  %>% group_by(lopnr) %>% sample_n(1) %>% ungroup()

}

df= mutate(df, maternal_tertiles= as.factor(ntile(maternal_age_c, 3)))

table(df$Resultfetus1)


#### we first plot the estimated probability of biochemical pregnancy loss among all losses


df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w', 
                                        'Fetal loss 13-22w', 'Fetal loss 22-28w', 'Fetal loss >28w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

#### Use estimated marginal means to get the estimated probability for each tertile
if (grepl('standard', snakemake@output[[1]])){


if (grepl('AID', snakemake@input[[1]])) {
m1= (glm(biok_loss ~ maternal_tertiles + prev_misc + year_cycle_c, data= df, family= binomial(link = "logit")))

} else {

m1= (glm(biok_loss ~ maternal_tertiles + prev_misc + year_transfer_c + Incubationdays, data= df, family= binomial(link = "logit")))
}
} else {

if (grepl('AID', snakemake@input[[1]])) {
m1= (glmer(biok_loss ~ maternal_tertiles + prev_misc + year_cycle_c + (1|lopnr), data=df, family= binomial(link = "logit")))

} else {
m1= (glmer(biok_loss ~ maternal_tertiles + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), data=df, family= binomial(link = "logit")))
}}
library(emmeans)

emm_df <- as.data.frame(emmeans(m1, ~ maternal_tertiles, type = "response"))

p1= ggplot(emm_df, aes(x = maternal_tertiles, y = prob, fill= maternal_tertiles, colour= maternal_tertiles)) +
geom_pointrange(aes(ymin= asymp.LCL,, ymax= asymp.UCL), size = .1, fatten= 0.2,
                position=position_dodge(0.05), shape= 21 ) +   
  scale_fill_manual(values = sPBIYlGn[c(1, 5, 9)]) +
  scale_colour_manual(values = sPBIYlGn[c(1, 5, 9)]) +
  labs(x = "Maternal age tertiles",
    y = "Predicted probability\n(95% CI)") +
  theme_cowplot(10) +
  theme(legend.position="none")

ggsave(snakemake@output[[1]], p1, width= 88, height= 60, units= 'mm')

# Estimate the effect of maternal age on biochemical pregnancy loss

if (grepl('standard', snakemake@output[[1]])){

if (grepl('AID', snakemake@input[[1]])) {
m1= (glm(biok_loss ~ maternal_age_c + prev_misc + year_cycle_c, data=df, family= binomial(link = "logit")))

} else {

m1= (glm(biok_loss ~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays, data=df, family= binomial(link = "logit")))
}
} else {

if (grepl('AID', snakemake@input[[1]])) {
m1= (glmer(biok_loss ~ maternal_age_c + prev_misc + year_cycle_c + (1|lopnr), data=df, family= binomial(link = "logit")))

} else {
m1= (glmer(biok_loss ~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), data=df, family= binomial(link = "logit")))
}}

glm_confs= data.frame(confint(m1, parm= c("maternal_age_c", "prev_misc"), method= 'Wald'))
names(glm_confs)= c('lo95', 'up95')
glm_confs$exposure= row.names(glm_confs)
glm_confs$lo95= exp(glm_confs$lo95)
glm_confs$up95= exp(glm_confs$up95) 
glm_sums= data.frame(summary(m1)$coefficients)
glm_sums$exposure= row.names(glm_sums)
glm_sums$Estimate= exp(glm_sums$Estimate)
glm_sums_cont= inner_join(glm_sums, glm_confs, by= 'exposure')
print('We are here')
glm_sums_cont$cases = sum(model.frame(m1)$biok_loss == 1, na.rm = TRUE)
glm_sums_cont$sample_size= nobs(m1)
glm_sums_cont$individuals= length(unique(model.frame(m1)$lopnr))

# Estimate the effect of maternal age tertiles on biochemical pregnancy loss

if (grepl('standard', snakemake@output[[1]])){
if (grepl('AID', snakemake@input[[1]])) {

m1= (glm(biok_loss ~ maternal_tertiles + prev_misc + year_cycle_c, data=df, family= binomial(link = "logit")))

} else {
m1= (glm(biok_loss ~ maternal_tertiles + prev_misc + year_transfer_c + Incubationdays, data=df, family= binomial(link = "logit")))

}} else {
if (grepl('AID', snakemake@input[[1]])) {
m1= (glmer(biok_loss ~ maternal_tertiles + prev_misc + year_cycle_c + (1|lopnr), data=df, family= binomial(link = "logit")))

} else {
m1= (glmer(biok_loss ~ maternal_tertiles + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), data=df, family= binomial(link = "logit")))
}}
glm_confs= data.frame(confint(m1, parm= c('maternal_tertiles2', 'maternal_tertiles3', 'prev_misc'), method = 'Wald'))

names(glm_confs)= c('lo95', 'up95')
glm_confs$lo95= exp(glm_confs$lo95)
glm_confs$up95= exp(glm_confs$up95)

glm_confs$exposure= row.names(glm_confs) 
glm_sums= data.frame(summary(m1)$coefficients)
glm_sums$Estimate= exp(glm_sums$Estimate)
glm_sums$exposure= row.names(glm_sums)

mat_tert= group_by(df, maternal_tertiles) %>% filter(!is.na(maternal_age_c), !is.na(prev_misc), !is.na(biok_loss), !is.na(year_transfer_c), !is.na(Incubationdays)) %>% summarize(cases= sum(biok_loss), sample_size= n())
mat_tert$individuals= length(unique(model.frame(m1)$lopnr))
glm_sums_bin= inner_join(glm_sums, glm_confs, by= 'exposure')

print('We are here 2')
names(mat_tert)= c('exposure', 'cases', 'sample_size', 'individuals')
print(mat_tert)
mat_tert$exposure= paste0('maternal_tertiles', mat_tert$exposure)

glm_sums_bin= left_join(glm_sums_bin, mat_tert, by= 'exposure' )

glm_df= bind_rows(glm_sums_bin, glm_sums_cont)

fwrite(glm_df, snakemake@output[[2]], sep= '\t')

### Estimate maternal age effects on duration of pregnancy loss

if (grepl('standard', snakemake@output[[1]])){
if (grepl('AID', snakemake@input[[1]])) {

m1= (fit_duration_model(gest_duration~ maternal_age_c + prev_misc + year_cycle_c + (1|lopnr), filter(df, misc == 1), force_lm = TRUE))

m2= (fit_duration_model(gest_duration~ maternal_age_c + prev_misc + year_cycle_c + (1|lopnr), filter(df, misc == 1, Resultfetus1 == 'Biochemical loss'), force_lm = TRUE))

m3= (fit_duration_model(gest_duration~ maternal_age_c + prev_misc + year_cycle_c + (1|lopnr), filter(df, misc == 1, Resultfetus1 != 'Biochemical loss'), force_lm = TRUE))


} else {
m1= (fit_duration_model(gest_duration~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), filter(df, misc == 1), force_lm = TRUE))

m2= (fit_duration_model(gest_duration~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), filter(df, misc == 1, Resultfetus1 == 'Biochemical loss'), force_lm = TRUE))

m3= (fit_duration_model(gest_duration~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), filter(df, misc == 1, Resultfetus1 != 'Biochemical loss'), force_lm = TRUE))

}} else {
if (grepl('AID', snakemake@input[[1]])) {
m1= (lmer(gest_duration~ maternal_age_c + prev_misc + year_cycle_c + (1|lopnr), filter(df, misc == 1)))

m2= (lmer(gest_duration~ maternal_age_c + prev_misc + year_cycle_c +  (1|lopnr), filter(df, misc == 1, Resultfetus1 == 'Biochemical loss')))

m3= (lmer(gest_duration~ maternal_age_c + prev_misc + year_cycle_c +  (1|lopnr), filter(df, misc == 1, Resultfetus1 != 'Biochemical loss')))

} else {
m1= (lmer(gest_duration~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), filter(df, misc == 1)))

m2= (lmer(gest_duration~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), filter(df, misc == 1, Resultfetus1 == 'Biochemical loss')))

m3= (lmer(gest_duration~ maternal_age_c + prev_misc + year_transfer_c + Incubationdays + (1|lopnr), filter(df, misc == 1, Resultfetus1 != 'Biochemical loss')))

}}

if (!is.null(m1)){
lm_confs= data.frame(confint(m1, parm= c('maternal_age_c', 'prev_misc'), method = 'Wald'))
names(lm_confs)= c('lo95', 'up95')
lm_confs$exposure= row.names(lm_confs)
 
lm_sums= data.frame(summary(m1)$coefficients)
lm_sums$exposure= row.names(lm_sums)

lm_sums_cont= inner_join(lm_sums, lm_confs, by= 'exposure')
lm_sums_cont$sample_size= nobs(m1)
lm_sums_cont$individuals= length(unique(model.frame(m1)$lopnr))
lm_sums_cont$population= 'All losses'

} 

if (!is.null(m2)){

lm_confs2= data.frame(confint(m2, parm= c('maternal_age_c', 'prev_misc'), method = 'Wald'))
names(lm_confs2)= c('lo95', 'up95')
lm_confs2$exposure= row.names(lm_confs2)

lm_sums2= data.frame(summary(m2)$coefficients)
lm_sums2$exposure= row.names(lm_sums2)

lm_sums_cont2= inner_join(lm_sums2, lm_confs2, by= 'exposure')
lm_sums_cont2$sample_size= nobs(m2)
lm_sums_cont2$individuals= length(unique(model.frame(m2)$lopnr))
lm_sums_cont2$population= 'Biochemical loss'

}


if (!is.null(m3)){

lm_confs3= data.frame(confint(m3, parm= c('maternal_age_c', 'prev_misc'), method = 'Wald'))
names(lm_confs3)= c('lo95', 'up95')
lm_confs3$exposure= row.names(lm_confs3)

lm_sums3= data.frame(summary(m3)$coefficients)
lm_sums3$exposure= row.names(lm_sums3)

lm_sums_cont3= inner_join(lm_sums3, lm_confs3, by= 'exposure')
lm_sums_cont3$sample_size= nobs(m3)
lm_sums_cont3$individuals= length(unique(model.frame(m3)$lopnr))

lm_sums_cont3$population= 'clinical loss'
}

if (!is.null(m1) & !is.null(m2) & !is.null(m3)) {
lm_sums_cont= bind_rows(lm_sums_cont, lm_sums_cont2)
lm_sums_cont= bind_rows(lm_sums_cont, lm_sums_cont3)

} else if (!is.null(m1) & !is.null(m2)) {
lm_sums_cont= bind_rows(lm_sums_cont, lm_sums_cont2)

} else if (!is.null(m1) & !is.null(m3)) {

lm_sums_cont= bind_rows(lm_sums_cont, lm_sums_cont3)

} else if (!is.null(m2) & !is.null(m3)) {

lm_sums_cont= bind_rows(lm_sums_cont2, lm_sums_cont3)
} else if (!is.null(m1)) {

lm_sums_cont= lm_sums_cont1
} else if (!is.null(m2)) {

lm_sums_cont= lm_sums_cont2
} else if (!is.null(m3)) {

lm_sums_cont= lm_sums_cont3
}




print('we are here 3')

lm= lm_sums_cont
fwrite(lm, snakemake@output[[3]], sep= '\t')

p1= ggplot(filter(df, misc == 1), aes(gest_duration, group= maternal_tertiles, fill = maternal_tertiles)) +
geom_density(alpha = 0.6) +
  scale_color_manual(values= sPBIYlGn[c(1, 5, 9)], name= 'Maternal age tertiles') +
  scale_fill_manual(values= sPBIYlGn[c(1, 5, 9)], name= 'Maternal age tertiles') +
  theme_cowplot(font_size= 10) +
  ylab('Density') +
  xlab('Gestational duration, days') + 
  theme(#legend.title = element_blank(),
        axis.text= element_text(size= 8),
        axis.line = element_line(color = "black", size = 0.2, lineend = "square"),
        axis.ticks.y = element_line(color = "black", size = 0.2),
        legend.position="bottom") +
xlim(0, 308)


ggsave(snakemake@output[[4]], p1, width= 88, height= 60, units= 'mm')

