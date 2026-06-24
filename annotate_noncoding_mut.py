import argparse
import subprocess
import sys
import os
import pandas as pd
import numpy as np

# ==========================================
# 1. Setup & Arguments
# ==========================================
def parse_args():
    parser = argparse.ArgumentParser(description="Replicate Non-coding Mutation Clustering & Annotation")
    
    # Required Inputs
    parser.add_argument("-i", "--input", required=True, help="Input Mutation File (No header. Cols: Chr, Start, End, PatientID, Ref, Alt)")
    parser.add_argument("-g", "--gtf", required=True, help="Reference GTF file")
    parser.add_argument("-o", "--out_prefix", required=True, help="Output file prefix")
    
    # Optional Inputs
    parser.add_argument("-e", "--enhancer", help="Input BED file (e.g. 5UTR, GeneHancer)")
    parser.add_argument("--genome", default="hg19", help="Genome version for HOMER (default: hg19)")
    
    # Parameters
    parser.add_argument("--merge_dist", type=str, default="50", help="Distance to merge (default: 50)")
    parser.add_argument("--min_patients", type=int, default=5, help="Min patients per cluster (default: 5)")
    parser.add_argument("--min_concentration", type=float, default=0.35, help="Min concentration score (default: 0.35)")
    
    return parser.parse_args()

def run_cmd(cmd):
    """Executes a shell command."""
    print(f"[CMD] {cmd}")
    try:
        subprocess.check_call(cmd, shell=True)
    except subprocess.CalledProcessError as e:
        sys.exit(f"[ERROR] Command failed: {e}")

def check_and_fix_chr_prefix(file_path, file_type='bed', out_path=None):
    """Ensures lines start with 'chr'. Handles standard BED/GTF formats."""
    print(f"[INFO] Checking 'chr' prefix for {file_path}...")
    try:
        if file_type == 'gtf':
            df = pd.read_csv(file_path, sep='\t', comment='#', header=None, nrows=5)
        else:
            df = pd.read_csv(file_path, sep='\t', header=None, nrows=5)
    except:
        return file_path 

    if df.empty: return file_path
    
    first_col = str(df.iloc[0, 0])
    if first_col.startswith('chr'):
        return file_path
    else:
        print(f"[INFO] Adding 'chr' prefix to {file_path}...")
        if out_path is None: out_path = file_path + ".tmp_chr_fix"
        cmd = f"awk '{{if($1 !~ /^chr/) $1=\"chr\"$1; print}}' OFS='\t' {file_path} > {out_path}"
        run_cmd(cmd)
        return out_path

# ==========================================
# 2. Main Logic
# ==========================================
def main():
    args = parse_args()
    temp_files = []

    # --- Pre-process: Fix prefixes ---
    input_muts = check_and_fix_chr_prefix(args.input, 'bed', f"{args.out_prefix}.input.chr_fixed.bed")
    input_gtf = check_and_fix_chr_prefix(args.gtf, 'gtf', f"{args.out_prefix}.gtf.chr_fixed.gtf")
    if input_muts != args.input: temp_files.append(input_muts)
    if input_gtf != args.gtf: temp_files.append(input_gtf)

    # --- Step 1 & 2: CDS Filter ---
    print("--- Step 1-3: Filtering and Clustering ---")
    cds_bed = f"{args.out_prefix}.temp.cds.bed"
    run_cmd(f"grep '\tCDS\t' {input_gtf} | cut -f 1,4,5 > {cds_bed}")
    temp_files.append(cds_bed)

    sorted_input = f"{args.out_prefix}.temp.sorted_input.bed"
    run_cmd(f"sort -k1,1 -k2,2n {input_muts} > {sorted_input}")
    
    noncoding_bed = f"{args.out_prefix}.temp.noncoding.bed"
    run_cmd(f"bedtools intersect -a {sorted_input} -b {cds_bed} -v > {noncoding_bed}")
    temp_files.append(sorted_input)
    temp_files.append(noncoding_bed)

    # --- Step 3: Clustering ---
    clusters_raw = f"{args.out_prefix}.temp.clusters_raw.bed"
    run_cmd(f"bedtools merge -i {noncoding_bed} -d {args.merge_dist} > {clusters_raw}")
    temp_files.append(clusters_raw)

    # --- Step 4: Calculate Scores ---
    clusters_mapped = f"{args.out_prefix}.temp.clusters_mapped.txt"
    run_cmd(f"bedtools intersect -a {clusters_raw} -b {noncoding_bed} -wo > {clusters_mapped}")
    temp_files.append(clusters_mapped)

    print("--- Calculating Concentration Scores ---")
    df = pd.read_csv(clusters_mapped, sep='\t', header=None, 
                     names=['C_Chr','C_Start','C_End', 'M_Chr','M_Start','M_End','PatID','Ref','Alt', 'Overlap'])

    grouped = df.groupby(['C_Chr', 'C_Start', 'C_End'])
    valid_clusters = []
    
    for (chrom, start, end), group in grouped:
        unique_patients = group['PatID'].nunique()
        if unique_patients < args.min_patients: continue
            
        max_patients_at_single_base = group.groupby('M_Start')['PatID'].nunique().max()
        concentration_score = max_patients_at_single_base / float(unique_patients)
        
        if concentration_score < args.min_concentration: continue
            
        mut_strs = group.apply(lambda x: f"{x['PatID']}:{x['M_Chr']}:{x['M_Start']}:{x['Ref']}>{x['Alt']}", axis=1).unique()
        valid_clusters.append([chrom, start, end, unique_patients, ",".join(mut_strs), round(concentration_score, 3)])

    out_df = pd.DataFrame(valid_clusters, columns=['Chr', 'Start', 'End', 'Count', 'Mutations', 'Score'])
    fn_merged = f"{args.out_prefix}_merged_{args.merge_dist}.txt"
    out_df.to_csv(fn_merged, sep='\t', index=False, header=False)
    print(f"[OUTPUT] Clusters written to: {fn_merged}")

    # --- Step 5: Annotation (HOMER) ---
    print("--- Step 5: Running HOMER ---")
    fn_homer = f"{args.out_prefix}_merged_{args.merge_dist}_homerAnno.txt"
    cmd_homer = f"annotatePeaks.pl {fn_merged} {args.genome} -annStats {args.out_prefix}.annStats.txt > {fn_homer}"
    run_cmd(cmd_homer)

    # --- Step 6: Robust Merging & Hierarchical Annotation ---
    print("--- Step 6: Linking Annotations (Robust Merge) ---")
    
    homer_df = pd.read_csv(fn_homer, sep='\t')
    
    homer_df['Join_Start'] = homer_df.iloc[:, 2] - 1  
    homer_df['Join_End'] = homer_df.iloc[:, 3]        
    homer_df['Join_Chr'] = homer_df.iloc[:, 1]        

    cols_to_drop = [c for c in ['Chr', 'Start', 'End'] if c in homer_df.columns]
    homer_df = homer_df.drop(columns=cols_to_drop)

    merged_df = pd.merge(out_df, homer_df, 
                         left_on=['Chr', 'Start', 'End'], 
                         right_on=['Join_Chr', 'Join_Start', 'Join_End'], 
                         how='inner')

    if args.enhancer:
        gh_file = check_and_fix_chr_prefix(args.enhancer, 'bed', f"{args.out_prefix}.gh.chr_fixed.bed")
        if gh_file != args.enhancer: temp_files.append(gh_file)
        gh_df = pd.read_csv(gh_file, sep='\t', header=None, names=['Chr','Start','End','Attr'])
        gh_lookup = {k:v for k,v in gh_df.groupby('Chr')}
    else:
        gh_lookup = {}

    final_output = []

    # 5. Iterate over the CORRECTLY MERGED data
    for idx, row in merged_df.iterrows():
        chrom = row['Chr']
        start = row['Start']
        end = row['End']
        
        genes = set()
        overlapped_bed = False

        # --- A. Check Input BED Logic first (Highest Priority) ---
        if args.enhancer and chrom in gh_lookup:
            ext_start = start - 100
            ext_end = end + 100
            gh_sub = gh_lookup[chrom]
            gh_starts = gh_sub['Start'].values
            gh_ends = gh_sub['End'].values

            # True interval overlap condition
            overlap = (gh_starts <= ext_end) & (gh_ends >= ext_start)
            matches = gh_sub[overlap]

            if not matches.empty:
                overlapped_bed = True
                for _, gh_row in matches.iterrows():
                    attr = str(gh_row['Attr'])
                    for p in attr.split(';'):
                        if 'connected_gene=' in p:
                            # Parse "connected_gene=ENSG00000X=5UTR"
                            parts = p.split('=')
                            if len(parts) >= 3:
                                genes.add(f"{parts[1]}|{parts[2]}")
                            elif len(parts) == 2:
                                # Fallback if just connected_gene=ENSG
                                genes.add(f"{parts[1]}|enhancer")

        # --- B. If NO overlap with BED, use HOMER Logic ---
        if not overlapped_bed:
            
            # Prefer 'Nearest Ensembl', fallback to 'Gene Name'
            g_name = row.get('Nearest Ensembl', 'Unknown')
            if pd.isna(g_name) or g_name == '-': 
                g_name = row.get('Gene Name', 'Unknown')
                if pd.isna(g_name) or g_name == '-':
                    g_name = 'Unknown'

            is_tss = False
            
            # Check Distance to TSS
            if 'Distance to TSS' in row:
                dist = row['Distance to TSS']
                try:
                    if str(dist) != 'NA' and str(dist) != 'nan':
                        if abs(int(dist)) <= 1000:
                            genes.add(f"{g_name}|TSS")
                            is_tss = True
                except ValueError: 
                    pass

            # If not near TSS, use HOMER Annotation column
            if not is_tss and 'Annotation' in row:
                raw_anno = str(row['Annotation'])
                if pd.notna(raw_anno) and raw_anno != 'nan' and raw_anno != 'NA':
                    # Remove spaces, split by '(', take the first portion
                    clean_anno = raw_anno.replace(" ", "").split('(')[0]
                    genes.add(f"{g_name}|{clean_anno}")
                else:
                    genes.add(f"{g_name}|Unknown")


        # --- Construct Output Line ---
        base_data = [row['Chr'], row['Start'], row['End'], row['Count'], row['Mutations'], row['Score']]
        
        if genes:
            gene_str = ",".join(sorted(list(genes)))
            final_output.append(base_data + [gene_str])

    # Write Final
    fn_final = f"{args.out_prefix}_merged_{args.merge_dist}_anno_promoter_genehancer.txt"
    with open(fn_final, 'w') as f:
        for line_data in final_output:
            f.write("\t".join(map(str, line_data)) + "\n")
            
    print(f"[OUTPUT] Final Corrected File: {fn_final}")

    # Cleanup
    for f in temp_files:
        if os.path.exists(f): os.remove(f)

if __name__ == "__main__":
    main()
