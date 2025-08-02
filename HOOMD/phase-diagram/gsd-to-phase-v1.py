import os
import glob
import numpy as np
import gsd.hoomd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks, peak_widths
from scipy.cluster.hierarchy import dendrogram, linkage
from sklearn.cluster import AgglomerativeClustering
import similaritymeasures
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from collections import defaultdict
import pandas as pd
import freud
import re

os.chdir('/rds/general/user/tw3024/home/001_P/HOOMD_calculations/007_phase_diagrams/phase_diagrams')

from scipy.spatial.distance import cdist
from scipy.spatial.distance import squareform

# Function to compute partial RDF
def compute_partial_rdf(positions, types, type_i, type_j, bins=100, r_max=2.5):
    """
    Compute partial RDF between particles of type_i and type_j.

    Parameters:
        positions (np.ndarray): shape (N, 3)
        types (np.ndarray): shape (N,), int type indices
        type_i, type_j (int): type IDs to compare (e.g. 0, 1)
    """
    idx_i = np.where(types == type_i)[0]
    idx_j = np.where(types == type_j)[0]

    pos_i = positions[idx_i]
    pos_j = positions[idx_j]

    distances = cdist(pos_i, pos_j).ravel()
    if type_i == type_j:
        distances = distances[distances > 0]  # remove self-pairs

    rdf, bin_edges = np.histogram(distances, bins=bins, range=(0, r_max), density=True)
    bin_centres = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    return rdf, bin_centres


# Function to compute RDF
# def compute_rdf(cluster_positions, bins=50, r_max=2.5):
#     from scipy.spatial.distance import pdist
#     distances = pdist(cluster_positions)
#     rdf, bin_edges = np.histogram(distances, bins=bins, range=(0, r_max), density=True)
#     bin_centres = 0.5 * (bin_edges[:-1] + bin_edges[1:])
#     return rdf, bin_centres

def get_largest_cluster_positions(snapshot, r_max=1.8, cluster_size_threshold=1):
    """
    Extract positions of the largest cluster from the snapshot.

    Parameters:
        snapshot: gsd.hoomd.Frame
            The snapshot to analyse
        r_max: float
            Maximum distance for neighbours to be considered part of the same cluster
        cluster_size_threshold: int
            Minimum size of a cluster to be considered

    Returns:
        cluster_positions: np.ndarray
            Positions of particles in the largest cluster
    """
    cl = freud.cluster.Cluster()
    cl.compute((snapshot.configuration.box, snapshot.particles.position), neighbors={'r_max': r_max})

    # Find the largest cluster that exceeds the size threshold
    largest_cluster_id = None
    largest_cluster_size = 0

    for cluster_id, cluster_keys in enumerate(cl.cluster_keys):
        cluster_size = len(cluster_keys)
        if cluster_size > largest_cluster_size and cluster_size > cluster_size_threshold:
            largest_cluster_id = cluster_id
            largest_cluster_size = cluster_size

    if largest_cluster_id is None:
        raise ValueError("No cluster larger than the size threshold was found.")

    cluster_indices = cl.cluster_keys[largest_cluster_id]
    cluster_positions = snapshot.particles.position[cluster_indices]

    return cluster_positions, cluster_indices

# Function to compute DTW distances for two
def compute_dtw_distance_matrix(rdfs, bin_centres):
    n = len(rdfs)
    dtw_matrix = np.zeros((n, n))

    for i in range(n):
        for j in range(i + 1, n):
            # Convert 1D RDF to 2D array for DTW
            rdf_i = np.vstack((bin_centres, rdfs[i])).T
            rdf_j = np.vstack((bin_centres, rdfs[j])).T

            # Compute DTW
            dtw, _ = similaritymeasures.dtw(rdf_i, rdf_j)
            dtw_matrix[i, j] = dtw
            dtw_matrix[j, i] = dtw  # Symmetric

    # Normalise the distance matrix
    max_dtw = np.max(dtw_matrix)
    if max_dtw > 0:
        dtw_matrix /= max_dtw

    return dtw_matrix

# Function to plot RDFs in a grid
# def plot_rdfs_grid(rdf_list, labels, bin_centres, output_file="rdfs.png"):
#     """
#     Plot RDFs grouped by j_ratio in a single 1D line chart.
#     Each j_ratio's RDFs are overlaid with transparency.
#     """
#     j_ratio_unique = sorted(set(label[0] for label in labels)) 
#     cmap = plt.get_cmap('tab10')

#     fig, ax = plt.subplots(figsize=(10, 6))

#     for j, j_ratio in enumerate(j_ratio_unique):
#         matching_indices = [idx for idx, label in enumerate(labels) if np.isclose(label[0], j_ratio)]
#         color = cmap(j % 10)
#         for idx in matching_indices:
#             ax.plot(bin_centres, rdf_list[idx], alpha=0.5, color=color, label=f"j={j_ratio}" if idx == matching_indices[0] else "")

#     ax.set_xlabel("r")
#     ax.set_ylabel("g(r)")
#     ax.set_title("RDFs grouped by j_ratio")
#     ax.legend(fontsize=8, loc='upper right', ncol=2)
#     plt.tight_layout()
#     plt.savefig(output_file)
#     plt.close()
#     print(f"Saved 1D RDF plot to {output_file}")

def plot_rdfs_grid(rdf_list, labels, bin_centres, output_file="rdfs.png"):
    """
    Plot RDFs grouped by j_ratio and pair_label with full legend.
    """
    cmap = plt.get_cmap('tab10')
    fig, ax = plt.subplots(figsize=(10, 6))

    for idx, (j_ratio, pair_label) in enumerate(labels):
        color = cmap(hash(pair_label) % 10)
        ax.plot(bin_centres, rdf_list[idx], alpha=0.5, color=color,
                label=f"j={j_ratio:.2f}, {pair_label}" if idx == 0 or (labels[idx - 1] != labels[idx]) else "")

    ax.set_xlabel("r")
    ax.set_ylabel("g(r)")
    ax.set_title("RDFs grouped by j_ratio and pair_label")
    ax.legend(fontsize=6, loc='upper right', ncol=2)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


# Function to plot j_ratio coloured by cluster (with possible multiple cluster colours)
def plot_coloured_by_cluster(j_ratio, cluster_labels, spacing=0.2, output_path="clusters_filled.png"):
    """
    Plot a 1D bar strip where each j_ratio value is colored by its cluster.
    If multiple clusters occur at the same j_ratio value, the bar is subdivided.
    """ 

    fig, ax = plt.subplots(figsize=(12, 2))
    cmap = plt.get_cmap('tab10')

    unique_u = sorted(set(j_ratio))
    
    cell_width = spacing
    xticks = []
    xtick_labels = []

    for u in unique_u:
        # Find all cluster labels associated with this j_ratio value
        labels_for_u = [
            cluster_labels[i]
            for i, uu in enumerate(j_ratio)
            if np.isclose(uu, u, atol=spacing / 2)
        ]
        unique_labels = sorted(set(labels_for_u))

        if not unique_labels:
            continue
        elif len(unique_labels) == 1:
            rect = patches.Rectangle(
                (u, 0),
                cell_width,
                1,
                color=cmap(unique_labels[0] % 10),
                alpha=0.7
            )
            ax.add_patch(rect)
        else:
            # Subdivide the vertical strip into segments by cluster
            n_sub = len(unique_labels)
            subcell_height = 1.0 / n_sub
            for idx_sub, cid in enumerate(unique_labels):
                rect = patches.Rectangle(
                    (u, idx_sub * subcell_height),
                    cell_width,
                    subcell_height,
                    color=cmap(cid % 10),
                    alpha=0.7
                )
                ax.add_patch(rect)

        # Add tick centered on the bar
        xticks.append(u + cell_width / 2)
        xtick_labels.append(str(u))

    ax.set_xlim(0, max(unique_u) + cell_width)
    ax.set_ylim(0, 1)
    ax.set_xticks(xticks)
    ax.set_xticklabels(xtick_labels)
    ax.set_yticks([])
    ax.set_xlabel("j_ratio")
    ax.set_title(f"1D Cluster Map Along j-axis (n_clusters = {n_clusters})")
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()
    print(f"Saved 1D cluster plot to {output_path}")


# Function to identify the first RDF peak
def compute_peak_table(pdf, bin_centres, height=None, prominence=None, rel_height=0.5):
    """
    Identify peaks in a PDF and compute their positions and widths.

    Parameters:
        pdf (array-like): The PDF values (e.g. RDF values)
        bin_centres (array-like): The corresponding bin centres for the PDF
        height (float, optional): Minimum height of a peak
        prominence (float, optional): Minimum prominence of a peak
        rel_height (float, optional): Relative height at which to measure the width

    Returns:
        first_peak_position (float): The position of the first peak
        first_peak_width (float): The width of the first peak at 'rel_height'
    """
    pdf = np.array(pdf)

    peaks, _ = find_peaks(pdf, height=height, prominence=prominence)
    if len(peaks) == 0:
        return np.nan, np.nan

    results_full = peak_widths(pdf, peaks, rel_height=rel_height)
    peak_positions = bin_centres[peaks]
    peak_widths_at_half_max = results_full[0]

    # Extract the first peak's position and width
    first_peak_position = peak_positions[0]
    first_peak_width = peak_widths_at_half_max[0]

    return first_peak_position, first_peak_width

def plot_rdf_coloured_by_jratio(rdfs, j_values, bin_centres, pair_label, output_dir="RDFs"):
    """
    Plot RDFs with colors based on j_ratio (not cluster), one figure per pair_label.
    """
    cmap = plt.get_cmap("Set1") # Only use Set1 for j_ratio have nine colours (should be change to continuous cmap)
    norm = plt.Normalize(min(j_values), max(j_values))
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)

    fig, ax = plt.subplots(figsize=(8, 5))
    for rdf, j in zip(rdfs, j_values):
        ax.plot(bin_centres, rdf, color=cmap(norm(j)), alpha=0.8)

    cbar = plt.colorbar(sm, ax=ax)
    cbar.set_label(r"$X_{\epsilon_w}/A_{\epsilon_w}$")


    # ax.set_title(f"RDFs by j_ratio – {pair_label}")
    ax.set_xlabel("r")
    ax.set_ylabel("g(r)")
    plt.tight_layout()
    
    # Save the figure in a subdirectory named after the pair_label
    output_subdir = os.path.join(output_dir, pair_label)
    os.makedirs(output_subdir, exist_ok=True)
    out_path = os.path.join(output_subdir, f"rdf_by_jratio_{pair_label}.png")
    plt.savefig(out_path, dpi=300)
    plt.close()
    print(f"Saved j_ratio-coloured RDF plot for {pair_label} to {out_path}")


# --------------------------
# Main analysis pipeline
# --------------------------
# base_dir_template = "t_{:02d}"
rdf_list = []
bin_centres_list = []
labels = []

# We now assume each t_XX folder has multiple runs (1..5 or so), i.e. t_XX/Y/*.gsd
# for t_idx in range(21):
#     t_dir = base_dir_template.format(t_idx)
#     if not os.path.isdir(t_dir):
#         continue

t_dir = "/rds/general/user/tw3024/home/001_P/HOOMD_calculations/007_phase_diagrams/0-gsd-outputs" 
gsd_files = glob.glob(os.path.join(t_dir, "*.gsd"))

all_files = os.listdir(t_dir)
print("All files in directory:")
for f in all_files:
    print(f"  {f}")

# for gsd_file in gsd_files:
#     print(f"Processing file: {gsd_file}")
#     try:
#         j_ratio = float(os.path.basename(gsd_file).split('_')[0])
#     except (ValueError, IndexError):
#         print(f"Unable to parse j_ratio from filename: {gsd_file}")
#         continue
    

for gsd_file in gsd_files:
    print(f"Processing file: {gsd_file}")

    # --- Extract j_ratio ---
    parts = os.path.basename(gsd_file).split('_')
    try:
        numerator = float(parts[6])       # 4th number
        denominator = 40.0                # fixed value
        j_ratio = numerator / denominator
        print(f"numerator = {numerator}, j_ratio = {j_ratio:.3f} from {gsd_file}")
    except (IndexError, ValueError) as e:
        print(f"Error extracting j_ratio from {gsd_file}: {e}")
        continue  # skip this file and move on

    # --- Load last frame ---
    try:
        traj = gsd.hoomd.open(gsd_file, 'r')
        last_frame = traj[-1]
        
        positions = last_frame.particles.position
        types = last_frame.particles.typeid  # this is an array of ints
        type_names = last_frame.particles.types  # this is a list of names like ['A', 'B']
    
    except Exception as e:
        print(f"Error loading file {gsd_file}: {e}")
        continue


    try:
        # --- Load largest cluster and types ---
        cluster_positions, cluster_indices = get_largest_cluster_positions(
            last_frame, r_max=1.8, cluster_size_threshold=10
        )
        cluster_types = types[cluster_indices]
        cluster_type_names = set([type_names[t] for t in cluster_types])
        print(f"Types present in largest cluster: {sorted(cluster_type_names)}")


        # --- Loop over all type pairs ---
        n_types = len(type_names)
        for i in range(n_types):
            for j in range(i, n_types):
                pair_label = f"{type_names[i]}{type_names[j]}"

                rdf, bin_centres = compute_partial_rdf(
                    cluster_positions, cluster_types, i, j, bins=100, r_max=1.9
                )
                smoothed_rdf = gaussian_filter1d(rdf, sigma=3.0)

                # Store RDF with type info + j_ratio
                rdf_list.append(smoothed_rdf)
                bin_centres_list.append(bin_centres)
                labels.append((j_ratio, pair_label))

    except ValueError as e:
        print(f"Skipping file {gsd_file}: {e}")



# If no RDFs were gathered, exit
if not rdf_list:
    print("No RDF data collected.")
    import sys
    sys.exit()

# Compute pairwise DTW distance matrix (using the first bin_centres for all)
dtw_matrix = compute_dtw_distance_matrix(rdf_list, bin_centres_list[0])

# Apply Agglomerative Clustering 
n_clusters = 5
clusterer = AgglomerativeClustering(n_clusters=n_clusters, metric="precomputed", linkage="average")
cluster_labels = clusterer.fit_predict(dtw_matrix)

#Global phase diagram plot make no sense here, so we skip it
# # Extract j_ratio for each run
# j_ratio = [label[0] for label in labels]

# # Plot RDFs as a grid
# plot_rdfs_grid(rdf_list, labels, bin_centres_list[0], output_file="j_ratio.png")

# # Plot coloured by cluster with subdivided cells
#plot_coloured_by_cluster(j_ratio, cluster_labels, spacing=0.2, output_file=f"j_ratio_coloured_by_clusters_filled_{n_clusters}.png")

# Compute first peak positions and widths for all RDFs
peak_positions = []
peak_widths_list = []

for rdf, bin_centres in zip(rdf_list, bin_centres_list):
    peak_position, peak_width = compute_peak_table(
        rdf, bin_centres, height=0.1, prominence=0.1, rel_height=0.5
    )
    peak_positions.append(peak_position)
    peak_widths_list.append(peak_width)

# Create a DataFrame for clustering and analysis
cluster_data = pd.DataFrame({
    'Cluster': cluster_labels,
    'Peak Position': peak_positions,
    'Peak Width': peak_widths_list
})

# Aggregate by clusters
cluster_summary = cluster_data.groupby('Cluster').agg(
    mean_peak_position=('Peak Position', 'mean'),
    std_peak_position=('Peak Position', 'std'),
    mean_peak_width=('Peak Width', 'mean'),
    std_peak_width=('Peak Width', 'std')
).reset_index()

# Pick colours for clusters
cluster_to_colour = plt.get_cmap('tab10')

# Plot mean peak positions with widths
fig, ax = plt.subplots(figsize=(10, 6))

for _, row in cluster_summary.iterrows():
    cluster_id = int(row['Cluster'])
    ax.bar(
        cluster_id,
        row['mean_peak_position'],
        yerr=row['mean_peak_width'],  # Using mean peak width as error
        color=cluster_to_colour(cluster_id % 10),
        capsize=5,
        alpha=0.7
    )

ax.set_xlabel('Cluster Type')
ax.set_ylabel('Mean Distance to First RDF Peak')
ax.set_title('Clusters vs Distance to First RDF Peak with Peak Widths')
ax.set_xticks(cluster_summary['Cluster'])
ax.set_xticklabels([f'Cluster {c}' for c in cluster_summary['Cluster']])

# Save the plot
plt.tight_layout()
plt.savefig("clusters_vs_rdf_peak_with_peak_table.png", dpi=300)
plt.close()

print("Coloured bar plot saved as 'clusters_vs_rdf_peak_with_peak_table.png'")

# Compute linkage matrix using DTW distance matrix
linked = linkage(squareform(dtw_matrix), method='average')

# Plot dendrogram
plt.figure(figsize=(12, 5))
dendrogram(linked, truncate_mode='level', p=20, color_threshold=None)
plt.title("Dendrogram of RDF Clustering")
plt.xlabel("Sample Index")
plt.ylabel("Distance")

# Set y-ticks every 0.5
y_max = plt.ylim()[1]
yticks_major = np.arange(0, np.ceil(y_max) + 0.5, 0.5)
plt.yticks(yticks_major)

# Add gridlines every 0.1 (minor ticks)
yticks_minor = np.arange(0, np.ceil(y_max) + 0.1, 0.1)
for y in yticks_minor:
    plt.axhline(y=y, color='gray', linestyle='--', linewidth=0.5, alpha=0.3)

plt.tight_layout()
plt.savefig("dendrogram.png", dpi=300)


# --- Group and plot by pair_label ---
rdf_by_type = defaultdict(list)
j_by_type = defaultdict(list)

for rdf, (j_ratio, pair_label) in zip(rdf_list, labels):
    rdf_by_type[pair_label].append(rdf)
    j_by_type[pair_label].append(j_ratio)


# Plot each pair_label with its corresponding j_ratio coloured by cluster

for pair_label in sorted(rdf_by_type.keys()):
    rdfs = rdf_by_type[pair_label]
    j_values = j_by_type[pair_label]

    print(f"\n📁 Processing pair type: {pair_label} with {len(rdfs)} RDFs")

    if len(rdfs) < 2:
        print(f"⚠️ Skipping {pair_label} — not enough data for clustering.")
        continue

    # Compute DTW distance matrix
    dtw_matrix = compute_dtw_distance_matrix(rdfs, bin_centres)

    # Clustering
    clusterer = AgglomerativeClustering(n_clusters=n_clusters, metric="precomputed", linkage="average")
    cluster_labels = clusterer.fit_predict(dtw_matrix)

    # ✅ Print how many RDFs in each cluster
    unique, counts = np.unique(cluster_labels, return_counts=True)
    print(f"Cluster distribution for {pair_label}:")
    for u, c in zip(unique, counts):
        print(f"  Cluster {u}: {c} RDFs")

    # Plot RDFs colored by cluster
    cmap = plt.get_cmap('tab10')
    plt.figure(figsize=(8, 5))

    # Force legend to include all clusters
    for cluster_id in range(n_clusters):
        plt.plot([], [], color=cmap(cluster_id % 10), label=f'Cluster {cluster_id}')

    for rdf, label in zip(rdfs, cluster_labels):
        plt.plot(bin_centres, rdf, color=cmap(label % 10), alpha=0.6)

    plt.title(f"Clustered RDFs – {pair_label}")
    plt.xlabel("r")
    plt.ylabel("g(r)")
    plt.legend()
    plt.tight_layout()

    rdf_dir = os.path.join("RDFs", pair_label)
    os.makedirs(rdf_dir, exist_ok=True)
    plt.savefig(os.path.join(rdf_dir, f"rdf_clusters_{pair_label}.png"), dpi=300)
    plt.close()
    print(f"Saved clustered RDF plot for {pair_label} to {rdf_dir}")

    # Plot RDFs again, this time colored by j_ratio
    plot_rdf_coloured_by_jratio(rdfs, j_values, bin_centres, pair_label, output_dir="RDFs")

    plot_coloured_by_cluster(j_values, cluster_labels, spacing=0.2, output_path=os.path.join("RDFs", f"j_ratio_coloured_by_clusters_filled_{n_clusters}_{pair_label}.png"))

    # --- Save dendrogram per pair_label ---
    linked = linkage(squareform(dtw_matrix), method="average")
    plt.figure(figsize=(10, 4))
    dendrogram(linked, truncate_mode="level", p=10, color_threshold=None)
    plt.title(f"Dendrogram_{pair_label}")
    plt.xlabel("Sample Index")
    plt.ylabel("DTW Distance")
    plt.tight_layout()
    
    dendro_path = os.path.join(rdf_dir, f"dendrogram_{pair_label}.png")
    plt.savefig(dendro_path, dpi=300)
    plt.close()
    print(f"Saved dendrogram for {pair_label} to {dendro_path}")
