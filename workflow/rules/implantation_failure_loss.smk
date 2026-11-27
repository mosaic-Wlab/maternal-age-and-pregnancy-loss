rule plot_rates_by_age:
        'Plot of implantation failure and miscarriage rate per maternal age.'
        input:
                'results/main_data/QIVF-QC-{oocytes}.txt'
        output:
                'results/figures/imp-and-loss-rates-by-maternal-age-{oocytes}.pdf',
                'results/figures/data/imp-and-loss-rates-by-maternal-age-{oocytes}.txt',
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/rates-per-age.R'

rule glm_mixed_model_pregnancy_loss_imp_failure:
        'Implement mixed glm for associations between maternal age and history of miscarriage on implantation and pregnancy loss.'
        input:
                'results/main_data/QIVF-QC-{oocytes}.txt',
        output:
                'results/figures/imp-and-loss-mixed-glm-{oocytes}.pdf',
                'results/figures/data/imp-and-loss-mixed-glm-{oocytes}.txt',
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/mixed-glm-implantation-preg-loss.R'

