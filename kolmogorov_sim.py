import os
import random
import gzip
import lzma
import pandas as pd
import matplotlib.pyplot as plt

def generate_genomic_sequence(length, mutation_rate=0.01):
    bases = ["A", "T", "C", "G"]
    seq = "".join(random.choice(bases) for _ in range(length))
    mutated_seq = "".join(
        random.choice(bases) if random.random() < mutation_rate else base
        for base in seq
    )
    return seq, mutated_seq

sequences = {}
for i in range(5):
    seq, mutated = generate_genomic_sequence(1000, mutation_rate=0.05)
    sequences[f"Seq{i}_original"] = seq
    sequences[f"Seq{i}_mutated"] = mutated


def compressed_size(data, method="gzip"):
    data_bytes = data.encode("utf-8")
    if method == "gzip":
        return len(gzip.compress(data_bytes))
    elif method == "lzma":
        return len(lzma.compress(data_bytes))
    else:
        raise ValueError("Unsupported compression method")

results = []
for name, seq in sequences.items():
    size_gzip = compressed_size(seq, "gzip")
    size_lzma = compressed_size(seq, "lzma")
    results.append({"Sequence": name, "Gzip_Size": size_gzip, "LZMA_Size": size_lzma})

df = pd.DataFrame(results)


def ncd(x, y, method="gzip"):
    Cx = compressed_size(x, method)
    Cy = compressed_size(y, method)
    Cxy = compressed_size(x + y, method)
    return (Cxy - min(Cx, Cy)) / max(Cx, Cy)

ncd_results = []
keys = list(sequences.keys())
for i in range(len(keys)):
    for j in range(i+1, len(keys)):
        n = ncd(sequences[keys[i]], sequences[keys[j]], method="gzip")
        ncd_results.append({"Seq1": keys[i], "Seq2": keys[j], "NCD": n})

ncd_df = pd.DataFrame(ncd_results)


os.makedirs("kolmogorov_sim", exist_ok=True)
df.to_csv("kolmogorov_sim/kolmogorov_sim_results.csv", index=False)
ncd_df.to_csv("kolmogorov_sim/ncd_matrix.csv", index=False)


df.set_index("Sequence")[["Gzip_Size", "LZMA_Size"]].plot(kind="bar", figsize=(10,6))
plt.title("Approx Kolmogorov Complexity (Compressed Sizes)")
plt.ylabel("Bytes")
plt.xticks(rotation=45)
plt.tight_layout()
plt.savefig("kolmogorov_sim/compressed_sizes.png")
plt.close()


pivot = ncd_df.pivot(index="Seq1", columns="Seq2", values="NCD")
plt.imshow(pivot, cmap="coolwarm", interpolation="nearest")
plt.colorbar(label="NCD")
plt.xticks(range(len(pivot.columns)), pivot.columns, rotation=90)
plt.yticks(range(len(pivot.index)), pivot.index)
plt.title("Normalized Compression Distance Heatmap")
plt.tight_layout()
plt.savefig("kolmogorov_sim/ncd_heatmap.png")
plt.close()


with open("kolmogorov_sim/README_summary.txt", "w") as f:
    f.write("Kolmogorov Complexity Simulation for Genomic Data\n")
    f.write("------------------------------------------------\n")
    f.write("1. Generated synthetic DNA sequences with random mutations.\n")
    f.write("2. Approximated Kolmogorov complexity using compression sizes (gzip, lzma).\n")
    f.write("3. Calculated Normalized Compression Distance (NCD) to compare sequence similarity.\n")
    f.write("4. Results are saved as CSV, plots, and this README.\n")

print("✅ Simulation complete! Check the 'kolmogorov_sim' folder for results.")


