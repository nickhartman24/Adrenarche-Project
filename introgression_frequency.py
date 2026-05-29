import pandas as pd

# Define files
gene_coordinate_path = "/pl/active/villanea_lab/nickhart_data/Epistasis/test_scripts_and_results/test_adrengene_coordinates.txt"  
introgression_map_path = "/pl/active/villanea_lab/data/modern_data/steinrucken_neanderthal_SNP_calls/CHBS_calls/CHBS_lax_{chr}_out.txt"  
output_file = "CHBS_adren_introgression_counts.txt" 
LIKELIHOOD_THRESHOLD = 0.89

# Function to process the introgression likelihoods and calculate the counts
def process_introgression_map(gene_coordinate_path, introgression_map_path, output_file):
    # Read the gene coordinates table
    gene_table = pd.read_csv(gene_coordinate_path, sep="\t")  # Assuming tab-separated file
    print("Gene table loaded:")
    print(gene_table.head())  # Debugging to confirm contents of gene table

    # Use only the relevant columns from the gene_coordinate file
    gene_table = gene_table[['GeneID', 'Chromosome', 'GeneStart', 'GeneEnd']]
    #Consistent formatitting of the gene table with the introgression map
    gene_table['Chromosome'] = 'chr' + gene_table['Chromosome'].astype(str)  
    gene_table.rename(columns={'GeneID': 'gene_id', 'Chromosome': 'chr', 'GeneStart': 'start', 'GeneEnd': 'end'}, inplace=True)
    
    # Create an empty list to store results
    results = []

    # Process chromosomes, with bug checks included
    for chrom in (1,10,18,19):
        print(f"Processing chromosome {chrom}...")
        
        # Read the introgression map for the current chromosome
        map_file = introgression_map_path.format(chr=f'chr{chrom}')
        try:
            introgression_map = pd.read_csv(map_file, sep="\t")
        except FileNotFoundError:
            print(f"File not found: {map_file}. Skipping...")
            continue

        print("Introgression map loaded:")
        print(introgression_map.head())  # Debugging to confirm contents of introgression map

        # Filter introgression map for the current chromosome 
        #(they are already subset, but the code kept bugging when I removed this chunk)
        introgression_map['chromosome'] = introgression_map['chromosome'].astype(str)
        introgression_map = introgression_map[introgression_map['chromosome'] == f'chr{chrom}']

        # Process each gene
        for _, gene in gene_table[gene_table['chr'] == f'chr{chrom}'].iterrows():
            gene_start, gene_end, gene_id = gene['start'], gene['end'], gene['gene_id']

            # Identify overlapping positions from the introgression map
            overlapping_positions = introgression_map[
                (introgression_map['position'] >= gene_start) & (introgression_map['position'] <= gene_end)
            ]

            # Process each overlapping position, and convert likelihoods to binary
            for _, position_row in overlapping_positions.iterrows():
                position = position_row['position']
                introgression_counts = position_row.iloc[2:]  # Individual likelihood values
                introgression_binary = (introgression_counts >= LIKELIHOOD_THRESHOLD).astype(int)
                introgression_sum = introgression_binary.sum()

                # Append results with GeneID
                results.append([chrom, gene_id, gene_start, gene_end, position, introgression_sum])

    # Save the results to a DataFrame and write to output file
    results_df = pd.DataFrame(results, columns=['chr', 'gene_id', 'gene_start', 'gene_end', 'position', 'sum_of_1s'])
    results_df.to_csv(output_file, sep="\t", index=False)
    print(f"Processing complete. Results written to {output_file}")

# Run the script
process_introgression_map(gene_coordinate_path, introgression_map_path, output_file)
