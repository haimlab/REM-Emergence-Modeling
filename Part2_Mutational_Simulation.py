"""
Codon Mutation Tracker and Functional Metric Simulator
------------------------------------------------------

This script simulates the mutation process of codons to evaluate how likely and how quickly
an input codon can evolve into one that encodes a specific target amino acid. It models realistic
mutation pathways based on substitution probabilities and estimates phenotypic consequences
(such as heat reactivity, infectivity, and non-neutralization) based on precomputed site-specific
probability tables.

INPUT:
- An Excel file (`input_file`) in wide format, where each cell contains one or more RNA codons (comma-separated) per site.
  Metadata columns like `ID`, `USUBJID`, `Patient`, and `Timepoint` are expected.
  Each column label (e.g., `113A`, `375H`) ends with a letter representing the target amino acid.
  
- Predefined dictionaries of probabilistic values:
    • `substitution_table`: nucleotide-level substitution likelihoods (used to simulate mutation steps)
    • `heat_prob`, `inf_prob`, `non_neut_prob`: site-specific probabilities for phenotypic outcomes
  
OUTPUT:
- A single Excel file (`output_file`) containing **three wide-format sheets**, each per sample:
    1. **Avg Steps**: Average number of nucleotide substitutions required to mutate a starting codon to a target codon.
    2. **Steps ≤ N**: Number of runs (out of `num_runs`) in which the codon mutated to a valid target codon within N steps.
    3. **Results**: Count of simulation runs where the resulting codon mutation was predicted to stay.
       (based on conditional probabilities: fast mutation → heat = 1 → infectivity = 1 → non_neut = 1).

HOW IT WORKS:
- For each site:
    • Randomly selects one of the input codons (if multiple are provided).
    • Simulates step-by-step base substitutions until the codon encodes the correct target amino acid.
    • Tracks how many steps it takes and how often it completes in ≤ N steps.
    • When the mutation is fast, it further evaluates probabilistic outcomes of heat, infectivity, and neutralization.
- Results are aggregated per sample and saved in Excel format using `openpyxl`.

Dependencies:
- pandas
- BioPython (for codon table lookups)
- openpyxl (Excel export)
"""

import pandas as pd
import random
from Bio.Data import CodonTable

# === Configuration ===
input_file = "/Volumes/rdss_hhaim/LAB PROJECTS/IC50 Estimation Project/Temsavir Resistance Project/Nucleotide analysis viiv/Nucleotide 581/Nucleotide_581_Cal/Emergence_Cal/Git-Simulations/Main_sim/Output/P1_20M_Codon_dist.xlsx"
output_file = "/Volumes/rdss_hhaim/LAB PROJECTS/IC50 Estimation Project/Temsavir Resistance Project/Nucleotide analysis viiv/Nucleotide 581/Nucleotide_581_Cal/Emergence_Cal/Git-Simulations/Main_sim/Output/Simulation_Results.xlsx"
sheet_name = "Start Codons"
num_runs = 1000
max_fast_steps = 2

# === Probability Tables ===
substitution_table = { ## Taken from Ti/Tv Values. 
    ('A', 'A'): 0, ('A', 'C'): 0.047, ('A', 'U'): 0.082, ('A', 'G'): 0.108,
    ('C', 'A'): 0.059, ('C', 'C'): 0, ('C', 'U'): 0.074, ('C', 'G'): 0.004,
    ('U', 'A'): 0.019, ('U', 'C'): 0.226, ('U', 'U'): 0, ('U', 'G'): 0.027,
    ('G', 'A'): 0.25, ('G', 'C'): 0.017, ('G', 'U'): 0.088, ('G', 'G'): 0
}

heat_prob = {
    '113A': 100, '116P': 37, '116Q': 82, '202E': 12, '204D': 43, '255M': 63,
    '375H': 81, '375I': 88, '375M': 100, '375N': 100, '375Y': 100, '423S': 15,
    '424R': 100, '426L': 100, '429R': 100, '434I': 100, '434K': 13,
    '434T': 77, '475I': 100, '475L': 78
}

inf_prob = {
    '113A': 100, '116P': 72.5, '116Q': 82.9, '202E': 32.9, '204D': 1.3, '255M': 17.4,
    '375H': 100, '375I': 83.2, '375M': 79.9, '375N': 100, '375Y': 100, '423S': 6.9,
    '424R': 67.9, '426L': 67.6, '429R': 100, '434I': 100, '434K': 9.5,
    '434T': 100, '475I': 62.8, '475L': 48.6
}

non_neut_prob = {
    '113A': 100, '116P': 4, '116Q': 12, '202E': 2, '204D': 1, '255M': 100,
    '375H': 100, '375I': 100, '375M': 100, '375N': 100, '375Y': 100, '423S': 1,
    '424R': 100, '426L': 100, '429R': 100, '434I': 28, '434K': 1,
    '434T': 79, '475I': 100, '475L': 100
}

print("Code Started running... please hold ")

# === Helper Functions ===
def get_codons_for_amino_acid(aa):
    """Return all valid codons (RNA) for a given amino acid"""
    table = CodonTable.unambiguous_rna_by_name["Standard"]
    return [k for k, v in table.forward_table.items() if v == aa]

def weighted_substitution(nuc_from):
    """Randomly substitute a nucleotide based on predefined substitution probabilities"""
    options = {
        nt: substitution_table[(nuc_from, nt)]
        for nt in 'ACUG' if nt != nuc_from and (nuc_from, nt) in substitution_table
    }
    return random.choices(list(options.keys()), weights=options.values())[0] if options else nuc_from

def simulate_mutation(start_codon, target_aa):
    """
    Simulate stepwise mutations from the input codon toward a target amino acid.
    Returns the number of steps taken to reach a valid target codon.
    """
    target_codons = get_codons_for_amino_acid(target_aa)
    codon = list(start_codon)
    if ''.join(codon) in target_codons:
        return 0
    steps = 0
    while ''.join(codon) not in target_codons:
        pos = random.choice([0, 1, 2])
        new_nt = weighted_substitution(codon[pos])
        if new_nt != codon[pos]:
            codon[pos] = new_nt
            steps += 1
    return steps

# === Main Simulation ===
df = pd.read_excel(input_file, sheet_name=sheet_name)
site_cols = df.columns.difference(['ID', 'USUBJID', 'Patient', 'Timepoint'])

# Initialize metrics to collect
tracker_metrics = {
    'Avg Steps': {},
    f'Steps ≤ {max_fast_steps}': {},
    'Results': {},
}

# Iterate over each row/sample
for idx, row in df.iterrows():
    metadata = row[['ID', 'USUBJID', 'Patient', 'Timepoint']].to_dict()
    sample_key = tuple(metadata.values())

    for metric in tracker_metrics:
        if sample_key not in tracker_metrics[metric]:
            tracker_metrics[metric][sample_key] = {}

    # Process each codon site for this sample
    for site in site_cols:
        codons = [c.strip() for c in str(row[site]).split(",")]
        target_aa = site[-1]
        target_codons = get_codons_for_amino_acid(target_aa)

        # If all codons already encode the correct amino acid, skip
        if all(c in target_codons for c in codons):
            for metric in tracker_metrics:
                tracker_metrics[metric][sample_key][site] = '-'
            continue

        step_list = []
        non_neut_count = 0

        # Run mutation simulation N times
        for _ in range(num_runs):
            codon = random.choice(codons)
            steps = simulate_mutation(codon, target_aa)
            step_list.append(steps)

            # Only track phenotypic outcomes for "fast" mutations
            if 0 < steps <= max_fast_steps:
                heat_hit = random.uniform(0, 100) <= heat_prob.get(site, 0)
                if heat_hit:
                    inf_hit = random.uniform(0, 100) <= inf_prob.get(site, 0)
                    if inf_hit:
                        non_neut_hit = random.uniform(0, 100) <= non_neut_prob.get(site, 0)
                        if non_neut_hit:
                            non_neut_count += 1

        # Record results for this site/sample
        tracker_metrics['Avg Steps'][sample_key][site] = round(sum(step_list)/num_runs, 2)
        tracker_metrics[f'Steps ≤ {max_fast_steps}'][sample_key][site] = sum(0 < s <= max_fast_steps for s in step_list)
        tracker_metrics['Results'][sample_key][site] = non_neut_count

# === Export Results ===
with pd.ExcelWriter(output_file, engine="openpyxl") as writer:
    for metric_name, data in tracker_metrics.items():
        rows = []
        for meta_vals, site_data in data.items():
            row = dict(zip(['ID', 'USUBJID', 'Patient', 'Timepoint'], meta_vals))
            row.update(site_data)
            rows.append(row)
        pd.DataFrame(rows).to_excel(writer, sheet_name=metric_name[:31], index=False)

print("Simulation Results are saved in:", output_file)
