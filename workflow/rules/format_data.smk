rule fetch_pregn_loss:
        'Generate data for recurrent and multiple miscarriage.'
        input:
                '/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/QIVF/SOS_IMPORTFIL_FINAL_230613.txt',
                '/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/Medicinska_Födelseregistret/UT_R_MFR_14517_2022.txt',
                '/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/Patientregistret/UT_R_PAR_OV_M_14517_2022.txt'
        output:
                'results/main_data/recurrent-multiple-loss.txt'
        conda:
                 '../envs/plots.yml'
        script:
                '../scripts/fetch-recurrent-loss.R'

rule format_main_data:
        'Format main data set.'
        input:
                '/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/QIVF/SOS_IMPORTFIL_FINAL_230613.txt',
                '/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/Medicinska_Födelseregistret/UT_R_MFR_14517_2022.txt',
                '/mnt/hdd/data/swed/Graviditetsrelaterade_infektioner_BoJ/SoS/Patientregistret/UT_R_PAR_OV_M_14517_2022.txt',
                'results/main_data/recurrent-multiple-loss.txt'
        output:
                'results/main_data/QIVF-QC-own-oocyte.txt',
                'results/main_data/QIVF-QC-oocyte-recipient.txt',
                'results/main_data/all-QIVF-QC.txt',
                'results/main_data/QIVF-QC-AID.txt',
        conda:
                '../envs/plots.yml'
        script:
                '../scripts/format-data.R'

