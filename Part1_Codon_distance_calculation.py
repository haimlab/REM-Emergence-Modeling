"""
Codon Distance Calculator
-------------------------

This script processes nucleotide-level codon data from an Excel spreadsheet to assess how different input codons are from codons that encode specific target amino acids.

INPUT:
- An Excel file (`input_file`) that contains per-sample nucleotide sequences in a wide format.
  For each codon site, three consecutive columns represent the three nucleotides of the codon.
- A list of `target_variables` (e.g., "113A") indicating:
    • The codon position (e.g., site 113)
    • The target amino acid (e.g., Alanine "A")
  These are used to look up valid codons for each amino acid using the standard RNA genetic code.

OUTPUT:
- An Excel file (`output_file`) with **three sheets**:
    1. **"Least Step Counts"**: Minimum number of nucleotide changes required to reach any valid codon for the target amino acid.
    2. **"Start Codons"**: All expanded codon interpretations (RNA) derived from the input codon, accounting for IUPAC ambiguity codes.
    3. **"Possible End Codons"**: The set of valid codons that can produce the target amino acid (identical for each sample per site).

HOW IT WORKS:
- For each codon position:
    • It extracts the three DNA bases from the input sheet.
    • Expands ambiguous nucleotides (e.g., N, R, Y) into all valid combinations using IUPAC definitions.
    • Converts DNA codons to RNA format (T → U).
    • Calculates the minimum nucleotide difference between each expanded codon and the valid codons for the target amino acid.
- Results are stored in a structured format and written to Excel using `openpyxl`.

Dependencies:
- pandas
- BioPython (for genetic code)
- openpyxl (Excel writing)
"""

# -*- coding: utf-8 -*-
import pandas as pd
from Bio.Data import CodonTable
from itertools import product

def calculate_distances(input_file, target_variables, output_file):
    # Load the standard RNA genetic code
    genetic_code = CodonTable.standard_rna_table

    # IUPAC ambiguity codes: map ambiguous nucleotides to all valid concrete options
    iupac_nucleotides = {
        "A": ["A"], "C": ["C"], "G": ["G"], "T": ["T"],
        "U": ["U"], "R": ["A", "G"], "Y": ["C", "T"],
        "S": ["G", "C"], "W": ["A", "T"], "K": ["G", "T"],
        "M": ["A", "C"], "B": ["C", "G", "T"], "D": ["A", "G", "T"],
        "H": ["A", "C", "T"], "V": ["A", "C", "G"], "N": ["A", "C", "G", "T"]
    }

    # Expand ambiguous codons into all possible 3-letter combinations
    def expand_ambiguous_codon(codon):
        return ["".join(p) for p in product(*(iupac_nucleotides[n] for n in codon))]

    # Count nucleotide differences between two codons
    def nucleotide_difference(codon1, codon2):
        return sum(1 for a, b in zip(codon1, codon2) if a != b)

    # Convert DNA codon to RNA codon (T → U)
    def dna_to_rna(dna_codon):
        return dna_codon.replace("T", "U")

    # Load the input Excel file into a DataFrame
    df = pd.read_excel(input_file)

    # Initialize metadata and output trackers
    basic_info = {col: df[col].tolist() for col in ["ID", "USUBJID", "Patient", "Timepoint"]}
    least_step_counts = basic_info.copy()
    start_codons = basic_info.copy()
    end_codons = basic_info.copy()

    # Open an Excel writer to save all result sheets
    summary_writer = pd.ExcelWriter(output_file, engine="openpyxl")

    # Loop through each target codon position + amino acid
    for target_variable in target_variables:
        target_number = int(''.join(filter(str.isdigit, target_variable)))
        target_amino_acid = ''.join(filter(str.isalpha, target_variable)).upper()

        # Get all valid RNA codons for the target amino acid
        target_codons = [codon for codon, aa in genetic_code.forward_table.items() if aa == target_amino_acid]
        if not target_codons:
            print(f"No codons found for {target_amino_acid}")
            continue

        # Identify the 3 input columns that represent this codon (e.g., 337, 338, 339 for site 113)
        col1, col2, col3 = target_number * 3 - 2, target_number * 3 - 1, target_number * 3
        valid_columns = set(map(str, df.columns))
        if not all(str(col) in valid_columns for col in [col1, col2, col3]):
            print(f"Missing columns: {col1}, {col2}, {col3}")
            continue

        # Initialize result columns for this site
        least_step_counts[target_variable] = []
        start_codons[target_variable] = []
        end_codons[target_variable] = [", ".join(target_codons)] * len(df)

        # Process each row/sample
        for _, row in df.iterrows():
            # Construct the DNA codon from three nucleotide columns
            start_codon_dna = (
                str(row.get(col1, "")) + str(row.get(col2, "")) + str(row.get(col3, ""))
            )

            # Expand ambiguous codons and convert to RNA
            expanded_dna = expand_ambiguous_codon(start_codon_dna)
            expanded_rna = [dna_to_rna(codon) for codon in expanded_dna]

            # For each valid codon, compute minimum distance to all expanded versions
            codon_distances = {
                target_codon: min(nucleotide_difference(possible_codon, target_codon) for possible_codon in expanded_rna)
                for target_codon in target_codons
            }

            # Determine the closest match (fewest changes required)
            least_step_count = min(codon_distances.values())

            # Store results
            least_step_counts[target_variable].append(least_step_count)
            start_codons[target_variable].append(", ".join(expanded_rna))

    # Save three result tables into the output Excel file
    pd.DataFrame(least_step_counts).to_excel(summary_writer, sheet_name="Least Step Counts", index=False)
    pd.DataFrame(start_codons).to_excel(summary_writer, sheet_name="Start Codons", index=False)
    pd.DataFrame(end_codons).to_excel(summary_writer, sheet_name="Possible End Codons", index=False)
    summary_writer.close()

    print(f"Summary saved to {output_file}")


# === Parameters ===
input_file = "Git-Simulations/Main_sim/Input/65_Pre_Nucleotide_HXBC2.xlsx"
target_variables = [
    '113A', '116P', '116Q', '202E', '204D', '255M', '375H', '375I', '375M', '375N',
    '375Y', '423S', '424R', '426L', '429R', '434K', '434T','434I', '475I', '475L'
]
output_file = "Git-Simulations/Main_sim/Output/P1_20M_Codon_dist.xlsx"

# === Run main function ===
calculate_distances(input_file, target_variables, output_file)
