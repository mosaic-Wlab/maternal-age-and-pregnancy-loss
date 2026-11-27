# Packages
library(scales)
library(dplyr)
library(ggplot2)
library(data.table)
library(lme4)
library(lmerTest)
library(cowplot)
library(sandwich)
library(lmtest)

sPBIYlGn= c("#FAE9A0FF", "#DBD797FF", "#BCC68DFF", "#9CB484FF", "#7DA37BFF", "#5E9171FF",
            "#3F7F68FF", "#1F6E5EFF", "#005C55FF")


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

df= filter(d, #Resultfetus1 != 'Liveborn',
           Resultfetus1 != 'Implantation failure', 
	!is.na(maternal_age_c),
	!is.na(prev_misc))

table(df$Resultfetus1)

df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w',
'Fetal loss 22-28w', 'Fetal loss >28w', 'Fetal loss 13-22w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

library(lme4)

biok_auto= filter(df, abort== 0, !is.na(biok), !is.na(maternal_age_c), !is.na(Incubationdays), !is.na(prev_misc), !is.na(year_transfer_c))

abort_auto= filter(df, biok== 0, !is.na(abort), !is.na(maternal_age_c), !is.na(Incubationdays), !is.na(prev_misc), !is.na(year_transfer_c))

fit_biok_autologous <- glm(
  biok ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c,
  data = filter(df, abort ==0),
  family = binomial())

fit_abort_autologous <- glm(
  abort ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c,
  data = filter(df, biok ==0),
  family = binomial())


fit <- glmer( biok_loss ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c + (1 | lopnr),
  data = df,
  family = binomial()
)
print('we are here')
fit_own= fit

coefs <- summary(fit)$coefficients
coefs= data.frame(coefs)
coefs$exposure= rownames(coefs)

ci <- confint(fit, parm = c("maternal_age_c" , 'prev_misc'), method = "Wald")
ci= data.frame(ci)
names(ci)= c('lo95', 'up95')
ci$exposure= rownames(ci)
tab= inner_join(coefs, ci, by= 'exposure')

tab$oocyte= 'Autologous'

age_grid <- seq(
  min(df$maternal_age_c, na.rm = TRUE),
  max(df$maternal_age_c, na.rm = TRUE),
  length.out = 200
)

library(emmeans)

emm <- emmeans(
  fit,
  ~ maternal_age_c,
  at = list(maternal_age_c = age_grid),
  type = "response"
)

emm_df <- as.data.frame(emm)
emm_df$oocyte= 'Autologous'


df2= df
d= fread(snakemake@input[[2]])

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

df= filter(d, #Resultfetus1 != 'Liveborn',
           Resultfetus1 != 'Implantation failure', !is.na(prev_misc), !is.na(maternal_age_c))


table(df$Resultfetus1)

df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w', 'Fetal loss 22-28w', 'Fetal loss >28w', 'Fetal loss 13-22w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

library(lme4)

biok_donated= filter(df, abort== 0, !is.na(biok), !is.na(maternal_age_c), !is.na(Incubationdays), !is.na(prev_misc), !is.na(year_transfer_c))

abort_donated= filter(df, biok== 0, !is.na(abort), !is.na(maternal_age_c), !is.na(Incubationdays), !is.na(prev_misc), !is.na(year_transfer_c))


fit_biok_donated <- glm(
  biok ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c,
  data = filter(df, abort ==0),
  family = binomial())

fit_abort_donated <- glm(
  abort ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c,
  data = filter(df, biok ==0),
  family = binomial())


fit <- glmer(
  biok_loss ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c +
    (1 | lopnr),
  data = df,
  family = binomial()
)

fit_recipient= fit

age_grid <- seq(
  min(df$maternal_age_c, na.rm = TRUE),
  max(df$maternal_age_c, na.rm = TRUE),
  length.out = 200
)

library(emmeans)

emm <- emmeans(
  fit,
  ~ maternal_age_c,
  at = list(maternal_age_c = age_grid),
  type = "response"
)

emm_df_recipient <- as.data.frame(emm)
emm_df_recipient$oocyte= 'Donated'

emm_df= bind_rows(emm_df, emm_df_recipient)

df= rbind(df, df2)

fit_interaction <- glmer(
  biok_loss ~ maternal_age_c * Oocytowndonated + prev_misc + Incubationdays + year_transfer_c + (1 | lopnr), data = df,
  family = binomial() )

print(summary(fit_interaction))


z= fread(snakemake@input[[3]])

z$Resultfetus1= with(z, ifelse(Resultfetus1== 'Biokemisk graviditet', 'Biochemical loss',
                               ifelse(Resultfetus1== 'Dodfott barn vecka 22+0 \x96 27+6', 'Fetal loss 22-28w',
                                      ifelse(Resultfetus1== 'Dodfott barn vecka 28+0 eller mer', 'Fetal loss >28w',
                                             ifelse(Resultfetus1== 'Levande fott barn', 'Liveborn',
                                                    ifelse(Resultfetus1== 'Spontan abort fore 13 veckor', 'Fetal loss <13w',
                                                           ifelse(Resultfetus1== '', 'Implantation failure', 'Fetal loss 13-22w')))))))

z$Resultfetus1= factor(z$Resultfetus1, levels= c('Implantation failure', 'Biochemical loss',
                                                 'Fetal loss <13w', 'Fetal loss 13-22w',
                                                 'Fetal loss 22-28w', 'Fetal loss >28w',
                                                 'Liveborn'))

df= filter(z, #Resultfetus1 != 'Liveborn',
           Resultfetus1 != 'Implantation failure', !is.na(prev_misc), !is.na(maternal_age_c))


table(df$Resultfetus1)

df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w', 'Fetal loss 22-28w', 'Fetal loss >28w', 'Fetal loss 13-22w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

library(lme4)

biok_AID= filter(df, abort== 0, !is.na(biok), !is.na(maternal_age_c), !is.na(prev_misc), !is.na(year_cycle_c))

abort_AID= filter(df, biok== 0, !is.na(abort), !is.na(maternal_age_c), !is.na(prev_misc), !is.na(year_cycle_c))


fit_biok_AID <- glm(
  biok ~ maternal_age_c + prev_misc + year_cycle_c,
  data = filter(df, abort == 0),
  family = binomial()
)


fit_abort_AID <- glm(
  abort ~ maternal_age_c + prev_misc + year_cycle_c,
  data = filter(df, biok ==0),
  family = binomial())


fit_AID <- glmer(
  biok_loss ~ maternal_age_c + prev_misc  + year_cycle_c +
    (1 | lopnr),
  data = df,
  family = binomial())


age_grid <- seq(
  min(df$maternal_age_c, na.rm = TRUE),
  max(df$maternal_age_c, na.rm = TRUE),
  length.out = 200
)

library(emmeans)

emm <- emmeans(
  fit_AID,
  ~ maternal_age_c,
  at = list(maternal_age_c = age_grid),
  type = "response"
)

emm_df_AID <- as.data.frame(emm)
emm_df_AID$oocyte= 'AID'

emm_df= bind_rows(emm_df, emm_df_AID)

emm_df <- emm_df %>%
  mutate(
    maternal_age = maternal_age_c + 30,
    oocyte = factor( oocyte,
      levels = c("Autologous", "Donated", "AID"),
      labels = c("Autologous", "Donated","AID")))


p1= ggplot(emm_df, aes(x = maternal_age, y = prob, colour = oocyte, fill = oocyte)) +
  geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL, colour = oocyte, fill = oocyte), alpha = 0.2) +
  facet_wrap(~ oocyte,  nrow = 1, scales = "fixed") +
  scale_fill_manual(values = sPBIYlGn[c(2, 4, 8)]) + 
  scale_colour_manual(values = sPBIYlGn[c(2,4,8)]) +
  geom_line(linewidth = 0.5) +
  scale_x_continuous( breaks = seq(20, 55, 5)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),  breaks = seq(0, 0.8, 0.2)) +
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(x = "Maternal age (years)",
    y = "Predicted probability\n(95% CI)") +
  theme_cowplot(10) +
  theme(legend.position="none")

ggsave(snakemake@output[[1]], p1, width= 180, height= 60, units= 'mm')


ci <- confint(fit, parm = c("maternal_age_c", "prev_misc"), method = "Wald")
coefs <- data.frame(summary(fit)$coefficients)

coefs$exposure = rownames(coefs)
ci= data.frame(ci)
names(ci)= c('lo95', 'up95')

ci$exposure= rownames(ci)

tab2 = inner_join(coefs, ci, by= 'exposure')

tab2$oocyte= 'Donated'

coefs <- summary(fit_AID)$coefficients
coefs= data.frame(coefs)
coefs$exposure= rownames(coefs)

ci <- confint(fit_AID, parm = c("maternal_age_c" , 'prev_misc'), method = "Wald")
ci= data.frame(ci)
names(ci)= c('lo95', 'up95')
ci$exposure= rownames(ci)
tab3= inner_join(coefs, ci, by= 'exposure')

tab3$oocyte= 'AID'


tab= bind_rows(tab, tab2)
tab= bind_rows(tab, tab3)
tab$Estimate= exp(tab$Estimate)
tab$lo95= exp(tab$lo95)
tab$up95= exp(tab$up95)

fwrite(tab, snakemake@output[[2]], sep= '\t')


#### Data frame for biochemical vs live birth and clinical vs live birth

extract_results <- function(
    fit,
    data,
    group,
    outcome,
    variables = c("maternal_age_c", "prev_misc"),
    cluster_var = "lopnr"
) {

  # Check that the model and dataset match
  if (nrow(data) != nobs(fit)) {
    stop(
      "Number of rows in data does not match ",
      "the observations used in the model."
    )
  }

  # Extract cluster IDs
  cluster_ids <- data[[cluster_var]]

  if (anyNA(cluster_ids)) {
    stop("Missing cluster IDs detected.")
  }

  # Calculate cluster-robust covariance matrix
  V_cluster <- sandwich::vcovCL(
    fit,
    cluster = cluster_ids,
    type = "HC1"
  )

  # Extract coefficients
  beta <- coef(fit)

  # Cluster-robust standard errors
  se <- sqrt(diag(V_cluster))

  # Calculate Wald statistics and p-values
  z <- beta / se
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)

  # Construct results table
  tab <- data.frame(
    exposure = names(beta),
    Estimate = as.numeric(beta),
    Std.Error = as.numeric(se),
    z.value = as.numeric(z),
    p.value = as.numeric(p),
    lo95 = as.numeric(beta - 1.96 * se),
    up95 = as.numeric(beta + 1.96 * se)
  )

  # Keep selected predictors
  tab <- tab %>%
    filter(exposure %in% variables) %>%
    mutate(
      OR = exp(Estimate),
      lower = exp(lo95),
      upper = exp(up95),
      group = group,
      outcome = outcome
    )

  return(tab)
}

tab1 <- extract_results( fit_biok_autologous, data= biok_auto, group = "Autologous", outcome = "Biochemical loss")

tab2 <- extract_results(  fit_abort_autologous, data= abort_auto, group = "Autologous", outcome = "Clinical loss")

tab3 <- extract_results(fit_biok_donated, data= biok_donated, group = "Donated", outcome = "Biochemical loss")

tab4 <- extract_results(fit_abort_donated, data= abort_donated, group = "Donated", outcome = "Clinical loss")

tab5 <- extract_results(fit_biok_AID, data= biok_AID, group = "AID", outcome = "Biochemical loss")

tab6 <- extract_results(fit_abort_AID, data= abort_AID, group = "AID", outcome = "Clinical loss")

results <- dplyr::bind_rows( tab1, tab2, tab3,tab4, tab5, tab6)

library(ggplot2)
library(cowplot)

results <- results %>%
  mutate(     group = factor(group,
      levels = c( "Autologous", "Donated", "AID")), outcome = factor(
      outcome, levels = c("Biochemical loss",  "Clinical loss" )))

p <- ggplot(filter(results, exposure== 'maternal_age_c'),  aes(x = OR,y = group,colour = outcome)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60") +
geom_errorbarh(aes(xmin = lower, xmax = upper), position = position_dodge(width = 0.5),height = 0.15, linewidth = 0.5) +
geom_point(position = position_dodge(width = 0.5),
  size = 2.5) +
  scale_x_log10(breaks = c(0.8, 0.9, 1, 1.1, 1.2, 1.3)) +
  scale_colour_manual( values = c("Biochemical loss" = sPBIYlGn[2],
      "Clinical loss" = sPBIYlGn[8])) +
  labs( x = "Adjusted odds ratio per additional year of maternal age",
    y = NULL,colour = NULL) +
  theme_cowplot(font_size = 11) +
  theme(    legend.position = "bottom",
    legend.text = element_text(size = 9),
    axis.text = element_text(size = 10))

ggsave(
  snakemake@output[[3]],
  plot = p,
  width = 160,
  height = 95,
  units = "mm",
  dpi = 600
)

fwrite(results, snakemake@output[[4]], sep= '\t')
