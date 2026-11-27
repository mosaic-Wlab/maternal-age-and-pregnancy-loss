rule glm_mixed_model_plots:
        'GLM mixed models for associations between maternal age and biochemical loss among all losses.'
        input:
                'results/main_data/QIVF-QC-own-oocyte.txt',
                'results/main_data/QIVF-QC-oocyte-recipient.txt',
                'results/main_data/QIVF-QC-AID.txt'
        output:
                'results/figures/biochemical-loss-mixed-glm.pdf',
                'results/figures/data/biochemical-loss-mixed-glm.txt',
                'results/figures/loss-vs-live-birth.pdf',
                'results/figures/data/loss-vs-live-birth.txt'
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/emmeans_glmm_biochemical_loss.R'

rule plot_biochemical_vs_clinical_loss:
        'Plot of biochemical to clinical loss by maternal age.'
        input:
                'results/main_data/QIVF-QC-{oocytes}.txt'
        output:
                'results/figures/biochemical-to-clinical-loss-by-maternal-age-{oocytes}.pdf',
                'results/figures/data/glm-biochemical-to-clinical-loss-by-maternal-age-{oocytes}.txt',
                'results/figures/data/lm-gest_duration-by-maternal-age-{oocytes}.txt',
                'results/figures/lm-gest_duration-by-maternal-age-{oocytes}.pdf'
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/lm-misc.R'


rule plot_biochemical_vs_clinical_loss_standard:
        'Plot of biochemical to clinical loss by maternal age.'
        input:
                'results/main_data/QIVF-QC-{oocytes}.txt'
        output:
                'results/figures/standard-biochemical-to-clinical-loss-by-maternal-age-{oocytes}.pdf',
                'results/figures/data/standard-glm-biochemical-to-clinical-loss-by-maternal-age-{oocytes}.txt',
                'results/figures/data/standard-lm-gest_duration-by-maternal-age-{oocytes}.txt',
                'results/figures/standard-lm-gest_duration-by-maternal-age-{oocytes}.pdf'
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/lm-misc.R'


rule plot_biochemical_vs_clinical_loss_male_infer:
        'Plot of biochemical to clinical loss by maternal age.'
        input:
                'results/main_data/QIVF-QC-{oocytes}.txt'
        output:
                'results/figures/{male_infer}-biochemical-to-clinical-loss-by-maternal-age-{oocytes}.pdf',
                'results/figures/data/glm-biochemical-to-clinical-loss-by-maternal-age-{oocytes}-{male_infer}.txt',
                'results/figures/data/lm-gest_duration-by-maternal-age-{oocytes}-{male_infer}.txt',
                'results/figures/lm-gest_duration-by-maternal-age-{male_infer}-{oocytes}.pdf'
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/lm-misc.R'

rule plot_all_outcome_against_all:
	'Plot risk of each outcome vs all other outcomes as reference.'
	input: 
		'results/main_data/QIVF-QC-own-oocyte.txt',
		'results/main_data/QIVF-QC-oocyte-recipient.txt',
		'results/main_data/QIVF-QC-AID.txt',
	output:
		'results/figures/all-vs-all-outcomes.pdf',
		'results/figures/data/all-vs-all-outcomes.txt',
	conda:
		'../envs/plots.yml'
	script:
		'../scripts/outcome_vs_all.R'
