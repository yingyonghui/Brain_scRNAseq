import scrublet as scr
import scipy.io
import matplotlib.pyplot as plt
import numpy as np
import os
import pandas as pd

# path
data_path = 'Matrix/'

#sample
sample_name_list = ["S1","S2", "S3", "C1", "C2", "C3", "FL1", "FL2", "FL3", "FH1", "FH2", "FH3"]

for each_sample in sample_name_list:
    print('\n'+each_sample+'\n')
    input_dir = data_path+each_sample
    counts_matrix_full = scipy.io.mmread(input_dir + '/matrix.mtx.gz').T.tocsc()
    out_df = pd.read_csv(input_dir + '/barcodes.tsv.gz', header = None, index_col=None, names=['barcode'])
    print(f"sample {each_sample}: orig.cell {counts_matrix_full.shape[0]}")

    scrub = scr.Scrublet(counts_matrix_full, expected_doublet_rate=0.06)
    # this is the default settings
    doublet_scores, predicted_doublets = scrub.scrub_doublets(min_counts=3, min_cells=3, min_gene_variability_pctl=85, n_prin_comps=30)

    scrub.plot_histogram()
    plt.savefig('./hist.'+each_sample+'.pdf')
    plt.close()

    out_df['doublet_scores'] = doublet_scores
    out_df['predicted_doublets'] = predicted_doublets
    out_df.to_csv('./doublet.'+each_sample+'.csv', index=False,header=True)


print("\nDoublet analysis done!")