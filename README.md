# Neuropil Compartments of the First-Instar Drosophila Brain

This repository accompanies Sections 2 and 3 of the first-instar (L1) *Drosophila* connectome.

## Aim

The neuropil of the first-instar larva is divided by the lineage tracts. In the electron-microscopy volume (and in light microscopy images) these bundles are the synapse-poor zones between dense synaptic clouds, and those zones form the boundaries of the major domains (compartments) in the brain. Thus, the delineation of a compartment uses three structural features:

- The contrast in synaptic density between a synaptic cloud and the tract channel beside it
- The specific lineage tract(s) that forms the boundary
- The innervation pattern of the lineages that enter the compartment

Compartment meshes are produced in `L1_Compartment-Atlas`, and the assignment of each synapse to a mesh is produced in `L1_Neuron-Typing`. This repository counts those synapses into directed weights between compartments, divides the counts by mesh volume, and draws the figures of the atlas.

Twelve Level 1 compartments are named in each hemisphere:

- Antennal lobe (AL)
- Lateral accessory lobe (LAL)
- Ventromedial cerebrum (VMC)
- Superior medial protocerebrum (SMP)
- Superior lateral protocerebrum (SLP)
- Ventrolateral protocerebrum (VLP)
- Anterior inferior protocerebrum (IPA)
- Lateral-medial inferior protocerebrum (IPLM)
- Posterior inferior protocerebrum (IPP)
- Tritocerebrum (TR)
- Larval optic neuropil (LON)
- Mushroom body (MB)

The tables also contain the subesophageal and ventral-nerve-cord segments (maxillary neuromere (`MXneu`) through abdominal segment A9 (`A9neu`)). Each segment is delineated using the entry portal of `Lineage 00` as its posterior boundary.

The lateral accessory lobe is an example of a Level 2 division. The DALd tract marks its dorso-posterior limit and the BAmv1/2 tract its ventro-posterior and lateral margins, and the five domains inside that boundary are medial (`LALm`), core-dorsal (`LALcd`), core-ventral (`LALcv`), lateral-dorsal (`LALld`), and lateral-ventral (`LALlv`).

## Guide to the Repository

| Item | Path |
| --- | --- |
| Figure 2 | `Notebooks/Figure_02_Compartment-Connectivity.ipynb`, exported as `Figures/Figure_02/Figure_02_Panels.pdf` |
| Level 1 weights | `Analysis_Outputs/Connectivity/Compartment_Connectivity_level1.parquet` |
| Level 2 weights | `Analysis_Outputs/Connectivity/Compartment_Connectivity_level2.parquet` |
| Level 2 connectivity | `Figures/Figure_02/Figure_02_Supplementary-02_Level2-Brain-Connectivity.pdf` and `Figure_02_Supplementary-03_Level2-VNC-Connectivity.pdf` |
| Weight distributions | `Figures/Figure_02/Figure_02_Supplementary-04_Level1-vs-Level2-Distributions.pdf` and `Figure_02_Supplementary-05_Central-Brains-vs-to-VNC-Distributions.pdf` |
| Synaptic density | `Analysis_Outputs/Density/` and `Figures/Figure_02/Figure_02_Supplementary-06_Compartment-Synaptic-Density.pdf` |
| Lateral accessory lobe | `Data_Helpers/LAL-Neurons/` and `Data_Helpers/Tracts/` |
| Figure 3 | `Notebooks/Figure_03_Lineage-Innervation-Level1.ipynb`, exported as `Figures/Figure_03/Figure_03.pdf` |
| Lineage focusness | `Analysis_Outputs/Lineage_Innervation-Focusness/Lineage_Focusness_level1.parquet` |
| Figure 3 supplements | `Figures/Figure_03/` |
| Sensory bundles | `Analysis_Outputs/Sensory_Innervation/` |

In the connectivity tables, compartment names end in `_Left` or `_Right`. Lineage matrices use `_Ipsi` and `_Contra` relative to the lineage.

At Level 1 the mushroom body is split into `MB-CA`, `MB-ACA`, and `MB-sansCA` for clarity of input, output, and local processing in the structure. The lateral horn (`LH`) is a Level 2 compartment. At Level 1, it is embedded in the `SLP`. Subesophageal and nerve-cord names end in `neu`.

`Data_Helpers/Tracts/BAmv12_Right_Tract.stl` and `Data_Helpers/Tracts/DALd_Right_Tract.stl` are the BAmv1/2 and DALd tract meshes.

## Connectivity Weight

For a source compartment $(s)$ and a target compartment $(t)$, the weight is the input the shared neurons collect in $s$, scaled by the fraction of the output in $t$ that those neurons account for.

$$
w(s \rightarrow t) = \left(\sum_{i \in \mathcal{S}} \mathrm{PSDs}_i(s)\right) \times \frac{\sum_{i \in \mathcal{S}} \mathrm{TBars}_i(t)}{\sum_{j \in t} \mathrm{TBars}_j(t)}
$$

| Term | Column | Meaning |
| --- | --- | --- |
| $s$ | `Source_Compartment` | Compartment the signal leaves |
| $t$ | `Target_Compartment` | Compartment the signal enters |
| $\mathcal{S}$ | — | Neurons with at least one postsynaptic density in $s$ and a fragment in $t$ |
| $\displaystyle\sum_{i \in \mathcal{S}} \mathrm{PSDs}_{i}(s)$ | `Source_PSDs` | Postsynaptic densities those neurons collect in $s$ |
| $\displaystyle\sum_{i \in \mathcal{S}} \mathrm{TBars}_{i}(t)$ | `Target_TBars` | T-bars those neurons contribute in $t$ |
| $\displaystyle\sum_{j \in t} \mathrm{TBars}_{j}(t)$ | `Total_TBars` | T-bars of every neuron with a fragment in $t$ |
| $w(s \rightarrow t)$ | `Weight` | `Source_PSDs` × `Target_TBars` / `Total_TBars` |

Pairs with an empty $\mathcal{S}$ are omitted. Intrinsic connectivity (within a compartment) follows the same rule.

The density tables in `Analysis_Outputs/Density/` have the following columns.

| Column | Definition |
| --- | --- |
| `Compartment` | Name, with the side suffix |
| `Num_PSDs`, `Num_TBars` | Postsynaptic densities and T-bars in the compartment |
| `Volume` | Mesh volume |
| `Vol_Norm` | `Volume` divided by the largest volume |
| `PSD_Vol_Norm`, `TBar_Vol_Norm` | Count per unit volume, times 10⁹ |

## Innervation Measures

Each innervation matrix has a `Lineage` row and one column per compartment. A cell is the fraction $p_{c}$ of that lineage’s synapses in compartment $c$, after the hemispheric average. Zeros are omitted from the entropy sum $(ln)$. Columns of the focusness tables are prefixed `PSDs_` or `TBars_`. The dendrite tables carry only the `PSDs_` columns. In the ratios below, the subscript names the synapse class.

| Column | Formula | Definition |
| --- | --- | --- |
| `PSDs_Entropy`, `TBars_Entropy` | $H = -\sum_{p_{c}>0} p_{c} \ln p_{c}$ | Shannon entropy of the row |
| `PSDs_Entropy_Neff`, `TBars_Entropy_Neff` | $e^{H}$ | Effective number of compartments (lineage breadth) |
| `PSDs_Simpson`, `TBars_Simpson` | $\lambda = \sum_{c} p_{c}^{2}$ | Simpson index |
| `PSDs_Simpson_Neff`, `TBars_Simpson_Neff` | $1/\lambda$ | Reciprocal of the Simpson index |
| `PSDs_Hierarchy`, `TBars_Hierarchy` | $h = e^{H}/(1/\lambda)$ | 1 for one compartment or an even spread, higher when one compartment dominates |
| `Breadth_Ratio` | $e^{H_{\mathrm{TBars}}}/e^{H_{\mathrm{PSDs}}}$ | Above 1 when outputs cover more compartments than inputs |
| `Hierarchy_Ratio` | $h_{\mathrm{TBars}}/h_{\mathrm{PSDs}}$ | Above 1 when outputs are more concentrated than inputs |

## Analysis Pipeline

Compartment labels come from the synapse tables in `L1_Neuron-Typing`. `PROJECTS_HOME` points at the directory that contains `L1_Compartment-Connectivity`, `L1_Neuron-Typing`, and `L1_Compartment-Atlas`. The figure notebooks read the parquet files in `Analysis_Outputs/` and the order arrays in `Data_Helpers/`. 

**Connectivity.** `Scripts/compartment_connectivity.py` reads `Synapse-by-Neuron_level1.parquet` and `Synapse-by-Neuron_level2.parquet` from `$PROJECTS_HOME/L1_Neuron-Typing/Analysis_Outputs/Synapses/` and writes the weight defined above to `Analysis_Outputs/Connectivity/`. Run it from the repository root.

```
python Scripts/compartment_connectivity.py
```

**Density.** `Scripts/compartment_density.py` sums T-bars and postsynaptic densities in the same tables and divides each sum by the compartment mesh volume. Mesh paths come from `Level1.npy` and `Level2.npy` in `L1_Compartment-Atlas`. It writes `Analysis_Outputs/Density/Compartment_Density_level1.parquet` and `Compartment_Density_level2.parquet`. Run it from the repository root.

```
python Scripts/compartment_density.py
```

**Lineage innervation.** `Scripts/lineage_focusness.py` reads the `Synapse-by-Lineage` tables and the fragment tables from the same `Synapses/` directory. Sensory lineages (`S-` and `BolwigsAxon`) and `Unbound` lineages are excluded. Compartments are labeled ipsilateral or contralateral from the lineage’s hemisphere, the hemispheres are averaged, and each lineage is normalized. 
For each level the script writes the innervation matrices and the focusness tables under `Analysis_Outputs/Lineage_Innervation-Focusness/`. Run it from the repository root.

```
python Scripts/lineage_focusness.py
```

**Sensory innervation.** `Scripts/sensory_innervation.py` repeats that collapse and normalization at Level 2 for sensory bundles (`S-` or `BolwigsAxon`). It writes `Analysis_Outputs/Sensory_Innervation/Sensory_Innervation_TBars_level2.parquet` and `Sensory_Innervation_PSDs_level2.parquet`. Run it from the repository root.

```
python Scripts/sensory_innervation.py
```

**Figures.** The notebooks in `Notebooks/` are run from that directory. They read the parquet files above and the order arrays in `Data_Helpers/`. The compartment-connectivity notebook also reads the central-brain synapse cloud and the lateral-accessory-lobe meshes from `L1_Compartment-Atlas`, plus the skeletons and tract meshes in `Data_Helpers/`. The notebooks write the PDFs in `Figures/Figure_02/` and `Figures/Figure_03/`.

## Requirements

Tables and figures use pandas, NumPy, matplotlib, seaborn, and SciPy. Parquet files are written with PyArrow. Skeleton geometry uses navis. The synapse-cloud panel uses Open3D. Panel labels use `place_panel_label` from `prats_helpers`. STL meshes are read with `connectome_analysis_claude`.

`PROJECTS_HOME` is required. The checkout is expected at `$PROJECTS_HOME/L1_Compartment-Connectivity`. External inputs are:

- `$PROJECTS_HOME/L1_Neuron-Typing` (the per-neuron and per-lineage synapse tables under `Analysis_Outputs/Synapses/`)
- `$PROJECTS_HOME/L1_Compartment-Atlas` (the mesh lists, the compartment meshes, and `Central-Brain_Compartments/Central_Brain_Synapses.pcd`)

The code is released under the GNU General Public License, version 3. The full text is in `LICENSE`.

## Repository Layout

```
L1_Compartment-Connectivity/
  Scripts/                  # Connectivity, density, lineage-innervation, and sensory-innervation scripts
  Notebooks/                # Figure 2 and Figure 3 notebooks
  Data_Helpers/             # Heatmap orderings, the Level 1 color map, descending and second-order lineage lists, lateral-accessory-lobe skeletons, and tract meshes
  Analysis_Outputs/         # Committed tables: Connectivity, Density, Lineage_Innervation-Focusness, and Sensory_Innervation
  Figures/Figure_02/        # Level 1 panels, Level 2 connectivity, weight distributions, and synaptic density
  Figures/Figure_03/        # Lineage innervation and its supplements, including the sensory bundles
  LICENSE                   # GNU GPL v3
```
