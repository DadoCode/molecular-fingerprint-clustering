# Molecular Fingerprint Clustering

Clustering 20,609 molecules by their 2048-bit Morgan fingerprints, then checking whether the resulting groups are chemically interpretable or only statistically convenient.

**Python · pandas · NumPy · scikit-learn · RDKit · Matplotlib · Seaborn**

![K-Means clusters projected onto the first two principal components](images/kmeans_clusters.png)

## The data

The dataset contains 20,609 molecules. Each molecule has a SMILES representation and a precomputed 2048-bit Morgan fingerprint.

Morgan fingerprints encode circular atom environments into a fixed-length binary vector. An active bit indicates that at least one encoded environment has been hashed to that position. Because the fingerprint is hashed, a bit should not be treated as a guaranteed one-to-one identifier for a single substructure: different environments can collide at the same bit position.

Molecules contain a median of 77 active bits, ranging from 8 to 177, with a right-skewed distribution.

![Distribution of active fingerprint bits per molecule](images/complexity_histogram.png)

Bit activation is highly uneven. Bit 80 is active in 99.8% of molecules; the next four most frequent bits occur in roughly 58–67% of the dataset, followed by a long tail of less common fingerprint features. This suggests substantial structural repetition within this particular dataset, while not implying that the same pattern holds across chemical space generally.

![Top 15 most common fingerprint bits](images/common_substructures.png)

## Clustering

K-Means is fitted on the full 2048-dimensional fingerprint matrix. PCA is applied separately and only used to project the data into two dimensions for visualisation.

```python
X = fp_data.to_numpy(dtype=np.float32)

kmeans = KMeans(n_clusters=3, random_state=42, n_init=10)
labels = kmeans.fit_predict(X)          # full 2048-D space

pca = PCA(
    n_components=2,
    svd_solver="randomized",
    random_state=42,
)
coords = pca.fit_transform(X)           # visualisation only
```

Using the pinned environment in `requirements.txt`, the model produces three near-evenly sized clusters:

| Cluster | Molecules | Representative chemistry |
|---|---:|---|
| 0 | 6,793 | Mostly hydrophobic aliphatic and alkyl-aromatic structures, including some halogenated chains |
| 1 | 6,949 | Polyhydroxylated carbohydrate / oligosaccharide-like structures |
| 2 | 6,867 | Peptide- and amino-acid-rich structures with amide and carboxyl groups |

Representative molecules are selected by their Euclidean distance to each K-Means centroid in the original 2048-dimensional fingerprint space. They are **not** selected from the 2D PCA projection.

![Representative molecules nearest each full-dimensional K-Means centroid](images/cluster_structures.png)

## Validation and caveats

**PCA explains 31.9% of the variance** across the first two components: 23.1% for PC1 and 8.9% for PC2. The visually clean separation is therefore useful for inspection, but it is still only a 2D projection of a 2048-dimensional representation.

**`k = 3` is defensible rather than uniquely optimal.** As a lightweight validation, K-Means was fitted for `k = 2` to `6` on a fixed 5,000-molecule sample. The silhouette score slightly favours `k = 2` (0.219) over `k = 3` (0.201), while inertia drops most strongly from 2 to 3 before flattening. I retain three clusters because the third group gives a useful, chemically interpretable separation.

![Inertia across candidate k values](images/kmeans_inertia.png)

![Silhouette score across candidate k values](images/silhouette_scores.png)

There is also a methodological limitation: K-Means uses Euclidean distance, whereas Tanimoto similarity is more conventional for binary molecular fingerprints. The current analysis is therefore best treated as an interpretable clustering exercise rather than a definitive chemical taxonomy.

## Running it

The dependency versions are pinned so that the notebook does not depend on whichever Python environment VS Code happens to select.

Python **3.11 or newer** is recommended.

```bash
git clone https://github.com/DadoCode/molecular-fingerprint-clustering.git
cd molecular-fingerprint-clustering

python -m venv .venv
source .venv/bin/activate        # macOS / Linux
# .venv\\Scripts\\activate       # Windows

python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m ipykernel install --user --name molecular-fingerprints --display-name "Python (molecular-fingerprints)"

jupyter notebook notebooks/clustering.ipynb
```

In VS Code, open the notebook and select **Python (molecular-fingerprints)** as the kernel before running all cells.

```text
├── notebooks/
│   └── clustering.ipynb
├── data/
│   └── molecules.csv.gz
├── images/
├── requirements.txt
└── README.md
```

The notebook automatically writes its figures to `images/`, so rerunning the analysis also refreshes the figures used in this README.

## Next steps

- Compare the clustering with a Tanimoto-based approach, which is better aligned with binary molecular fingerprints.
- Test UMAP to see whether the apparent 2D separation persists under a nonlinear projection.
- Explore clustering methods that do not require fixing `k` in advance.
- Validate the inferred groups against an external chemical classification rather than relying only on representative structures.

## Notes

From the MSc in Chemical Process Engineering at UCL (Data-Driven Process Engineering). The dataset was provided with the module; the analysis is mine.

## References

Rogers, D. & Hahn, M. (2010). Extended-Connectivity Fingerprints. *Journal of Chemical Information and Modeling*, 50(5), 742–754.

Bajusz, D., Rácz, A. & Héberger, K. (2015). Why is Tanimoto index an appropriate choice for fingerprint-based similarity calculations? *Journal of Cheminformatics*, 7, 20.

Landrum, G. RDKit: Open-Source Cheminformatics Software.

## License

MIT — see `LICENSE`.
