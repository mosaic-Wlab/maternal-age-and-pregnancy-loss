# Packages

library(dplyr)
library(ggplot2)
library(data.table)
library(lme4)
library(lmerTest)
library(cowplot)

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

df= filter(d, Resultfetus1 != 'Liveborn',
           Resultfetus1 != 'Implantation failure',
        !is.na(maternal_age_c),
        !is.na(prev_misc))

table(df$Resultfetus1)

df$biok= ifelse(df$Resultfetus1== 'Biochemical loss', 1, 0)

df$abort= ifelse(df$Resultfetus1 %in% c('Fetal loss <13w',
'Fetal loss 22-28w', 'Fetal loss >28w', 'Fetal loss 13-22w'), 1, 0)

df$biok_loss= ifelse(df$biok== 1, 1, ifelse(df$abort== 1, 0, NA))

if (grepl('AID', snakemake@input[[1]])){ 
fit_biok <- glmer(
  biok ~ maternal_age_c + prev_misc + year_cycle_c +
    (1 | lopnr),
  data = filter(df, abort ==0),
  family = binomial()
)

fit_abort <- glmer(
  abort ~ maternal_age_c + prev_misc + year_cycle_c +
    (1 | lopnr),
  data = filter(df, biok ==0),
  family = binomial()
)

} else {
fit_biok <- glmer(
  biok ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c +
    (1 | lopnr),
  data = filter(df, abort ==0),
  family = binomial()
)

fit_abort <- glmer(
  abort ~ maternal_age_c + prev_misc + Incubationdays + year_transfer_c +
    (1 | lopnr),
  data = filter(df, biok ==0),
  family = binomial()
)

}



