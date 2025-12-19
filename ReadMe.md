# Codon distance + mutational simulation (Main_sim)

This folder contains a **two-step workflow**:

- **Part 1 (`Part1_Codon_distance_calculation.py`)**: expands ambiguous **DNA** codons (IUPAC), converts them to **RNA**, and computes the **minimum nucleotide substitutions** needed to reach codons encoding specific target amino acids.
- **Part 2 (`Part2_Mutational_Simulation.py`)**: reads the Part 1 “Start Codons” output and runs a **Monte Carlo mutation simulation** (weighted nucleotide substitutions) to estimate:
  - expected mutation steps to reach the target amino acid
  - how often it happens “fast” (≤ N steps)
  - how often “fast” mutations also pass **heat**, **infectivity**, and **non-neutralization** probability filters

---

## Folder layout

- `Input/`
  - `65_Pre_Nucleotide_HXBC2.xlsx` (example input)
- `Output/`
  - `P1_20M_Codon_dist.xlsx` (Part 1 output; used as Part 2 input)
  - `Simulation_Results.xlsx` (Part 2 output)
- `Part1_Codon_distance_calculation.py`
- `Part2_Mutational_Simulation.py`

---

## Inputs (expected format)

### Part 1 input Excel (`Input/65_Pre_Nucleotide_HXBC2.xlsx`)

- **Metadata columns required**: `ID`, `USUBJID`, `Patient`, `Timepoint`
- **Codon columns**: three consecutive nucleotide columns per codon position.
  - For a target position `N` (e.g., `113A`), the script reads columns:
    - \(3N-2\), \(3N-1\), \(3N\) (e.g., for 113 → 337, 338, 339)
  - Column headers in the Excel are expected to match those numbers (often as strings).
- **Nucleotides**: DNA letters with optional IUPAC ambiguity codes (e.g., `N`, `R`, `Y`, etc.). The script expands ambiguity into all concrete codons.

### Part 2 input Excel (Part 1 output)

Part 2 reads:

- file: `Output/P1_20M_Codon_dist.xlsx`
- sheet: `Start Codons`

Each site column (e.g., `113A`, `375H`) contains a comma-separated list of **RNA codons** (e.g., `AUG, AUA, ...`) per sample.

---

## Outputs

### Part 1 output (`Output/P1_20M_Codon_dist.xlsx`)

Sheets:

- **`Least Step Counts`**: per-sample, per-site minimum nucleotide substitutions needed to reach *any* codon encoding the target amino acid
- **`Start Codons`**: per-sample, per-site expanded **RNA codons** (comma-separated)
- **`Possible End Codons`**: per-site list of all RNA codons encoding the target amino acid

### Part 2 output (`Output/Simulation_Results.xlsx`)

Sheets:

- **`Avg Steps`**: average number of substitution steps across `num_runs`
- **`Steps ≤ N`**: count of runs (out of `num_runs`) that reached the target amino acid in **1..N steps** (note: step=0 is excluded)
- **`Results`**: count of “fast” runs (1..N steps) that also pass:
  - heat (by `heat_prob[site]`)
  - infectivity (by `inf_prob[site]`)
  - non-neutralization (by `non_neut_prob[site]`)

---

## How to run

### Install dependencies

```bash
python -m pip install pandas biopython openpyxl
```

### Run Part 1

```bash
python Main_sim/Part1_Codon_distance_calculation.py
```

### Run Part 2

```bash
python Main_sim/Part2_Mutational_Simulation.py
```

---

## Configuration (where to edit)

### Part 1 (`Part1_Codon_distance_calculation.py`)

Edit at the bottom of the file:

- `input_file`
- `target_variables` (e.g., `113A`, `375H` …)
- `output_file`

### Part 2 (`Part2_Mutational_Simulation.py`)

Edit near the top:

- `input_file` (should point to Part 1 output)
- `sheet_name` (default: `Start Codons`)
- `output_file`
- `num_runs` (default: 1000; higher = slower but more stable)
- `max_fast_steps` (N used for “fast mutation” threshold)
- probability tables:
  - `substitution_table` (RNA bases `A,C,U,G`)
  - `heat_prob`, `inf_prob`, `non_neut_prob` (values are percentages 0–100)

#### Note:
  In here, for running different scenarios we will be changing the max_fast_steps, substitution values to be 1 for nullifing the effect and heat_prob, inf_prob, non_neut_prob to 100 for all cases for removing it's effect

