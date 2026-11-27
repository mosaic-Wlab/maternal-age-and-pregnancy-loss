rule describe_all:
        ''
        input:
                'results/main_data/all-QIVF-QC.txt',
        output:
                'results/description/descriptive-stats-all.txt'
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/description.R'

rule describe_data_by_oocytes:
        ''
        input:
                'results/main_data/QIVF-QC-{oocytes}.txt',
        output:
                'results/description/descriptive-stats-{oocytes}.txt'
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/description.R'

rule describe_by_exposure:
        ''
        input:
                'results/main_data/QIVF-QC-{oocytes}.txt',
        output:
                'results/description/descriptive-stats-{exposure}-{oocytes}.txt'
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/description.R'

