import gzip
import random
import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
import seaborn as sns
from scipy.cluster.hierarchy import linkage

# -----------------------------
# AUTOCORRELATION FUNCTION
# -----------------------------

def autocorrelation(seq, max_lag):

    seq = str(seq).upper()
    N = len(seq)

    # skip short reads
    if N <= max_lag:
        return None

    r = np.zeros(max_lag + 1)

    for k in range(max_lag + 1):

        comparisons = N - k

        matches = 0

        for i in range(comparisons):
            if seq[i] == seq[i + k]:
                matches += 1

        r[k] = matches / comparisons

    return r


# -----------------------------
# PARAMETERS
# -----------------------------

fastq_file =  "../FastQ_piPolB/barcode06.fastq.gz"

n_reads = 500
max_lag = 200

# -----------------------------
# LOAD RANDOM READS
# -----------------------------

print("Loading reads...")

with gzip.open(fastq_file, "rt") as handle:

    reads = []

    for i, record in enumerate(SeqIO.parse(handle, "fastq")):

        if i >= 100000:
            break

        reads.append(record)

print(f"Total reads: {len(reads)}")


# Random subset
selected_reads = random.sample(reads, n_reads)


# -----------------------------
# COMPUTE AUTOCORRELATION
# -----------------------------

print("Computing autocorrelations...")

matrix = []

for record in selected_reads:

    r = autocorrelation(record.seq, max_lag)

    if r is not None:
        matrix.append(r)

matrix = np.array(matrix)


# -----------------------------
# PLOT HEATMAP
# -----------------------------

#matrix_norm = matrix / (matrix[:, [0]] + 1e-9)

# hierarchical clustering
link = linkage(matrix, method="ward")

# clustered heatmap
sns.clustermap(
    matrix,
    row_linkage=link,
    col_cluster=False,   # usually you don't want to cluster lags
    cmap="viridis",
    figsize=(10, 12)
)

plt.show()

plt.show()