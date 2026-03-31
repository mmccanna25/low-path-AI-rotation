import json
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# === 1. Load Auspice JSON ===
with open("avian-flu_ha.json") as f:
    data = json.load(f)

# === 2. Extract nodes ===
nodes = data["tree"]["children"] if "tree" in data else data["nodes"]

# Recursive function to flatten tree (important!)
def extract_nodes(node, results):
    if "name" in node:
        results.append(node)
    for child in node.get("children", []):
        extract_nodes(child, results)

all_nodes = []
extract_nodes(data["tree"], all_nodes)

# === 3. Extract subtype ===
records = []

for n in all_nodes:
    attrs = n.get("node_attrs", {})
    
    # subtype may be stored here
    subtype = None
    if "subtype" in attrs:
        subtype = attrs["subtype"].get("value")
    
    # fallback: try parsing from strain name
    if not subtype and "name" in n:
        subtype = n["name"]

    if subtype:
        records.append({"subtype": subtype})

metadata = pd.DataFrame(records)

# === 4. Extract HA and NA ===
metadata["HA"] = metadata["subtype"].str.extract(r"H(\d+)")
metadata["NA"] = metadata["subtype"].str.extract(r"N(\d+)")

# Drop bad rows
metadata = metadata.dropna(subset=["HA", "NA"])

# Convert to int
metadata["HA"] = metadata["HA"].astype(int)
metadata["NA"] = metadata["NA"].astype(int)

# === 5. Count combinations ===
heatmap_matrix = (
    metadata.groupby(["HA", "NA"])
    .size()
    .unstack(fill_value=0)
)

# === 6. Plot heatmap ===
plt.figure(figsize=(10, 8))

sns.heatmap(
    heatmap_matrix,
    annot=True,
    fmt="d",
    cmap="viridis"
)

plt.xlabel("NA subtype")
plt.ylabel("HA subtype")
plt.title("HA–NA Association Heatmap")
plt.tight_layout()

plt.show()