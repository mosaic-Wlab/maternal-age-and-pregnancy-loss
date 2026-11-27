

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


robust_logistic <- function(outcome, data, predictors) {

  formula <- reformulate(
    predictors,
    response = paste0("as.numeric(outcome4 == '", outcome, "')")
  )

  model <- glm(formula, data = data, family = binomial())

  robust <- coeftest(
    model,
    vcov. = vcovCL(model, cluster = ~ lopnr, type = "HC1")
  )

  ci <- confint(robust)

  data.frame(
    variable = rownames(robust),
    OR = exp(robust[, 1]),
    lower = exp(ci[, 1]),
    upper = exp(ci[, 2]),
    p_value = robust[, 4],
    row.names = NULL
  )
}

d= fread(snakemake@input[[1]])#fread('results/main_data/QIVF-QC-own-oocyte.txt')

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
           #Resultfetus1 != 'Implantation failure',
        !is.na(maternal_age_c),
        !is.na(prev_misc))

df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w',
'Fetal loss 22-28w', 'Fetal loss >28w', 'Fetal loss 13-22w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

library(dplyr)

df <- df %>%
  mutate(
    outcome4 = case_when(
      Resultfetus1 == "Implantation failure" ~
        "Implantation failure",

      Resultfetus1 == "Biochemical loss" ~
        "Biochemical loss",

      Resultfetus1 %in% c(
        "Fetal loss <13w",
        "Fetal loss 13-22w",
        "Fetal loss 22-28w",
        "Fetal loss >28w"
      ) ~ "Clinical loss",

      Resultfetus1 == "Liveborn" ~
        "Live birth",

      TRUE ~ NA_character_
    ),

    outcome4 = factor(
      outcome4,
      levels = c(
        "Live birth",
        "Implantation failure",
        "Biochemical loss",
        "Clinical loss"
      )
    )
  )
  
table(df$outcome4, useNA = "ifany")

predictors <- c(
  "maternal_age_c",
  "year_transfer_c",
  "prev_misc",
  "Incubationdays"
)

auto_implantation= robust_logistic("Implantation failure", df, predictors)

  
auto_biok=  robust_logistic("Biochemical loss", df, predictors)
  
auto_clinical=  robust_logistic("Clinical loss", df, predictors)
  
auto_live=  robust_logistic("Live birth", df, predictors)

d= fread(snakemake@input[[2]])# fread('results/main_data/QIVF-QC-oocyte-recipient.txt')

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
           #Resultfetus1 != 'Implantation failure',
        !is.na(maternal_age_c),
        !is.na(prev_misc))

df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w',
'Fetal loss 22-28w', 'Fetal loss >28w', 'Fetal loss 13-22w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

library(dplyr)

df <- df %>%
  mutate(
    outcome4 = case_when(
      Resultfetus1 == "Implantation failure" ~
        "Implantation failure",

      Resultfetus1 == "Biochemical loss" ~
        "Biochemical loss",

      Resultfetus1 %in% c(
        "Fetal loss <13w",
        "Fetal loss 13-22w",
        "Fetal loss 22-28w",
        "Fetal loss >28w"
      ) ~ "Clinical loss",

      Resultfetus1 == "Liveborn" ~
        "Live birth",

      TRUE ~ NA_character_
    ),

    outcome4 = factor(
      outcome4,
      levels = c(
        "Live birth",
        "Implantation failure",
        "Biochemical loss",
        "Clinical loss"
      )
    )
  )
  
predictors <- c(
  "maternal_age_c",
  "year_transfer_c",
  "prev_misc",
  "Incubationdays"
)

donated_implantation= robust_logistic("Implantation failure", df, predictors)

  
donated_biok=  robust_logistic("Biochemical loss", df, predictors)
  
donated_clinical=  robust_logistic("Clinical loss", df, predictors)
  
donated_live=  robust_logistic("Live birth", df, predictors)

d= fread(snakemake@input[[3]])#fread('results/main_data/QIVF-QC-AID.txt')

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
           #Resultfetus1 != 'Implantation failure',
        !is.na(maternal_age_c),
        !is.na(prev_misc))

df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w',
'Fetal loss 22-28w', 'Fetal loss >28w', 'Fetal loss 13-22w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

library(dplyr)

df <- df %>%
  mutate(
    outcome4 = case_when(
      Resultfetus1 == "Implantation failure" ~
        "Implantation failure",

      Resultfetus1 == "Biochemical loss" ~
        "Biochemical loss",

      Resultfetus1 %in% c(
        "Fetal loss <13w",
        "Fetal loss 13-22w",
        "Fetal loss 22-28w",
        "Fetal loss >28w"
      ) ~ "Clinical loss",

      Resultfetus1 == "Liveborn" ~
        "Live birth",

      TRUE ~ NA_character_
    ),

    outcome4 = factor(
      outcome4,
      levels = c(
        "Live birth",
        "Implantation failure",
        "Biochemical loss",
        "Clinical loss"
      )
    )
  )
 
predictors <- c(
  "maternal_age_c",
  "year_cycle_c",
  "prev_misc"
)

AID_implantation= robust_logistic("Implantation failure", df, predictors)

  
AID_biok=  robust_logistic("Biochemical loss", df, predictors)
  
AID_clinical=  robust_logistic("Clinical loss", df, predictors)
  
AID_live=  robust_logistic("Live birth", df, predictors)

library(dplyr)
library(ggplot2)
library(cowplot)

results <- bind_rows(auto_implantation %>% mutate(group = "Autologous IVF", outcome = "Implantation failure"), 
auto_biok %>% mutate(group = "Autologous IVF", outcome = "Biochemical loss"),
auto_clinical %>% mutate(group = "Autologous IVF", outcome = "Clinical loss"),
auto_live %>% mutate(group = "Autologous IVF", outcome = "Live birth"),
donated_implantation %>% mutate(group = "Donor-oocyte IVF", outcome = "Implantation failure"),
donated_biok %>% mutate(group = "Donor-oocyte IVF", outcome = "Biochemical loss"),
donated_clinical %>% mutate(group = "Donor-oocyte IVF", outcome = "Clinical loss"),
donated_live %>% mutate(group = "Donor-oocyte IVF", outcome = "Live birth"), 
AID_implantation %>% mutate(group = "AID", outcome = "Implantation failure"),
AID_biok %>% mutate(group = "AID", outcome = "Biochemical loss"),
AID_clinical %>% mutate(group = "AID", outcome = "Clinical loss"), 
AID_live %>% mutate(group = "AID", outcome = "Live birth")) %>% filter(variable == "maternal_age_c")
  
results <- results %>%
  mutate(group = factor( group, levels = c(
        "Autologous IVF", "Donor-oocyte IVF", "AID" ) ),
    outcome = factor(outcome, levels = c( "Implantation failure", "Biochemical loss", "Clinical loss", "Live birth" )))

p <- ggplot(results, aes(x = OR, y = outcome, colour = outcome)) +
  geom_vline( xintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_errorbar( aes( xmin = lower, xmax = upper ), orientation = "y", width = 0.15, linewidth = 0.6) +
  geom_point(size = 2.8) +
  facet_wrap(~ group,nrow = 1) +
  scale_x_log10(breaks = seq(0.90, 1.10, 0.05)) +
  scale_colour_manual(values = c( "Implantation failure" = sPBIYlGn[2], "Biochemical loss" = sPBIYlGn[4], "Clinical loss" = sPBIYlGn[6], "Live birth" = sPBIYlGn[8])) +
  labs(x = "Adjusted odds ratio per additional year of maternal age", y = NULL) +
  theme_cowplot(font_size = 11) +
  theme( legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10)  )

ggsave(
  snakemake@output[[1]],
  plot = p,
  width = 160,
  height = 95,
  units = "mm",
  dpi = 600
)

fwrite(results, snakemake@output[[2]], sep= '\t')

