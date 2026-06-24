import argparse
import pandas as pd
import numpy as np
import os
import subprocess
import sys

# ==========================================
# 1. Setup & Arguments
# ==========================================
def parse_args():
    parser = argparse.ArgumentParser(description="Somatic eQTL Analysis (PCAWG) with CNA Support")
    
    # Inputs
    parser.add_argument("--mutations", required=True, help="Annotated mutation file (from Step 1)")
    parser.add_argument("--expression", required=True, help="Gene Expression Matrix")
    parser.add_argument("--cna", required=True, help="CNA Matrix (Gene x Sample). Values: 0=WT, +=Amp, -=Del")
    parser.add_argument("--covariates", required=True, help="Global Covariates (Gender, Race, etc)")
    parser.add_argument("--out_prefix", required=True, help="Output file prefix")
    
    # Parameters
    parser.add_argument("--peer_factors", type=int, default=10, help="Number of PEER factors (default: 10)")
    parser.add_argument("--fdr_threshold", type=float, default=0.20, help="FDR threshold (default: 0.20)")
    
    return parser.parse_args()

def run_r_script(script_content, script_name="temp_script.R"):
    with open(script_name, "w") as f:
        f.write(script_content)
    try:
        #cmd = f"Rscript {script_name}"
        #print(f"[INFO] Executing R step: {script_name}...")
        #subprocess.check_call(cmd, shell=True)
        cmd = f"Rscript {script_name} > r_debug_log.txt 2>&1"
        print(f"[INFO] Executing R step: {script_name}... (Logging output to r_debug_log.txt)")
        subprocess.check_call(cmd, shell=True)
    except subprocess.CalledProcessError as e:
        sys.exit(f"[ERROR] R script failed.\n{e}")
    finally:
        if os.path.exists(script_name):
            os.remove(script_name)

# ==========================================
# 2. Main Logic
# ==========================================
def main():
    args = parse_args()
    
    # --- Step A: Load All Data ---
    print("[INFO] Loading Expression, Covariates, and CNA...")
    exp_df = pd.read_csv(args.expression, sep='\t', index_col=0)
    cov_df = pd.read_csv(args.covariates, sep='\t', index_col=0)
    cna_df = pd.read_csv(args.cna, sep='\t', index_col=0)
    
    # Align Samples across ALL 3 matrices
    common_samples = sorted(list(set(exp_df.columns) & set(cov_df.index) & set(cna_df.columns)))
    
    if len(common_samples) == 0:
        sys.exit("[ERROR] No common samples found between Expression, Covariates, and CNA.")
        
    print(f"[INFO] Found {len(common_samples)} common patients.")
    
    # Subset Data
    exp_df = exp_df[common_samples]
    cna_df = cna_df[common_samples] # Align columns
    cov_df = cov_df.loc[common_samples] # Align rows
    
    os.makedirs("eQTL_input", exist_ok=True)
    
    # Save for R
    exp_file = "eQTL_input/expression.csv"
    cna_file = "eQTL_input/cna.csv"
    cov_file = "eQTL_input/covariates.csv"
    
    exp_df.to_csv(exp_file)
    cna_df.to_csv(cna_file)
    cov_df.to_csv(cov_file)
    
    # --- Step B: Run PEER (Covariate Correction) ---
    print(f"[INFO] Calculating {args.peer_factors} PEER factors...")
    peer_script = f"""
    library(peer)
    expr = read.csv("{exp_file}", row.names=1, check.names=FALSE)
    covs = read.csv("{cov_file}", row.names=1, check.names=FALSE)
    expr = t(as.matrix(expr))
    covs = t(as.matrix(covs))
    
    model = PEER()
    PEER_setPhenoMean(model, expr)
    PEER_setNk(model, {args.peer_factors}) 
    PEER_setAdd_mean(model, TRUE)
    if (ncol(covs) > 0) {{ PEER_setCovariates(model, as.matrix(t(covs))) }}
    PEER_update(model)
    
    factors = PEER_getX(model)
    write.table(factors, "eQTL_input/peer_factors.csv", sep=",", quote=FALSE, row.names=rownames(expr))
    """
    run_r_script(peer_script, "run_peer.R")
    
    # --- Step C: Process Mutation Clusters ---
    print("[INFO] Parsing Mutation Clusters...")
    
    try:
        df_anno = pd.read_csv(args.mutations, sep='\t', header=None)
        df_anno = df_anno.groupby([0, 1, 2, 3, 4, 5])[6].apply(lambda x: ','.join(x.astype(str))).reset_index()
    except Exception as e:
        sys.exit(f"[ERROR] Could not read mutation file: {e}")

    locus_ids = []
    locus_data = [] 
    gene_map = []   
    
    for idx, row in df_anno.iterrows():
        if len(row) < 7: continue
            
        locus_id = f"{row[0]}:{row[1]}-{row[2]}"
        
        # Parse Targets
        if pd.isna(row[6]): continue
        targets = str(row[6]).split(',')
        valid_targets = []
        for t in targets:
            if '|' in t:
                valid_targets.append(t.split('|')[0])
        if not valid_targets: continue
        
        # Parse Patients
        mut_str = str(row[4])
        pats_with_mut = set()
        if pd.notna(mut_str):
            entries = mut_str.split(',')
            for entry in entries:
                # Handle PCAWG format "ID:..." or standard "ID__..."
                if ':' in entry:
                    pats_with_mut.add(entry.split(':')[0].strip())
                elif '__' in entry:
                    pats_with_mut.add(entry.split('__')[0].strip())
        
        binary_row = [1 if samp in pats_with_mut else 0 for samp in common_samples]
        if sum(binary_row) < 2: continue 
        
        locus_ids.append(locus_id)
        locus_data.append(binary_row)
        
        for g in valid_targets:
            gene_map.append([g, locus_id])

    mut_df = pd.DataFrame(locus_data, index=locus_ids, columns=common_samples)
    mut_df.to_csv("eQTL_input/mutation_matrix.csv")
    map_df = pd.DataFrame(gene_map, columns=["Gene", "Locus"])
    map_df.to_csv("eQTL_input/gene_locus_map.csv", index=False)
    
    print(f"[INFO] Matrix ready. {len(locus_ids)} loci mapped to {len(set(map_df['Gene']))} genes.")
    
    # --- Step D: eQTL Statistics with CNA (R Script) ---
    print("[INFO] Running Lasso Regression with CNA control...")
    
    eqtl_script = f"""
    library(glmnet)
    library(methods)
    library(qvalue)
    
    # Load Data
    expr = read.csv("eQTL_input/expression.csv", row.names=1, check.names=FALSE)
    cna  = read.csv("eQTL_input/cna.csv", row.names=1, check.names=FALSE)
    factors = read.csv("eQTL_input/peer_factors.csv", row.names=1, check.names=FALSE)
    muts = read.csv("eQTL_input/mutation_matrix.csv", row.names=1, check.names=FALSE)
    gene_map = read.csv("eQTL_input/gene_locus_map.csv", stringsAsFactors=FALSE)
    # Optional methylation (Samples x Genes, like CNA / expression)
    meth = NULL
    if(file.exists("eQTL_input/methylation.csv")) {{
        meth = read.csv("eQTL_input/methylation.csv", row.names=1, check.names=FALSE)
    }}
    
    muts = t(muts)
    expr = t(expr)
    cna  = t(cna) # Samples x Genes
    factors = factors[ , colSums(is.na(factors))==0]
    if(!is.null(meth)) meth = t(meth)

    # Align (robust intersection across all matrices)
    common = Reduce(intersect, list(rownames(expr), rownames(factors), rownames(cna), rownames(muts)))
    if(!is.null(meth)) common = intersect(common, rownames(meth))
    expr = expr[common, , drop=FALSE]
    cna  = cna[common, , drop=FALSE]
    factors = factors[common, , drop=FALSE]
    muts = muts[common, , drop=FALSE]
    if(!is.null(meth)) meth = meth[common, , drop=FALSE]
    
    results = data.frame(Gene=character(), P=numeric(), Loci=character(), stringsAsFactors=FALSE)
    results_loci = data.frame(Gene=character(), Locus=character(), Coef=numeric(), P=numeric(), GeneP=numeric(), stringsAsFactors=FALSE)
    genes = unique(gene_map$Gene)
    
    for(g in genes) {{
        # Data Validity Checks
        if(!(g %in% colnames(expr))) next
        if(!(g %in% colnames(cna))) next  # Skip if no CNA data for this gene
        use_meth = (!is.null(meth) && (g %in% colnames(meth)))
        
        y = expr[, g]
        cna_vec = cna[, g] # Gene-specific CNA vector
        if(use_meth) meth_vec = meth[, g]
        
        loci_ids = gene_map$Locus[gene_map$Gene == g]
        loci_ids = loci_ids[loci_ids %in% colnames(muts)]
        if(length(loci_ids) == 0) next
        
        x_mut = muts[, loci_ids, drop=FALSE]
        
        # --- MODEL BUILDING ---
        # Matrix: Mutations + CNA + PEER Factors
        # We add CNA as a fixed covariate (like PEER factors)
        
        full_mat = cbind(x_mut, cna_vec, factors)

        # Penalty Factor:
        # 1 = Penalize (Mutations)
        # 0 = Keep Always (CNA + PEER Factors)
        p_fac = c(rep(1, ncol(x_mut)), 0, rep(0, ncol(factors)))
        
        # Matrix: Mutations + (optional) Methylation + CNA + PEER Factors
        # Keep covariates unpenalized; penalize mutations only.

        if(use_meth) {{
            full_mat = cbind(x_mut, cna_vec, meth_vec, factors)
            p_fac = c(rep(1, ncol(x_mut)), 0, 0, rep(0, ncol(factors)))
        }} else {{
            full_mat = cbind(x_mut, cna_vec, factors)
            p_fac = c(rep(1, ncol(x_mut)), 0, rep(0, ncol(factors)))
        }}
        
        tryCatch({{
            set.seed(42)
            cvfit = cv.glmnet(as.matrix(full_mat), y, penalty.factor=p_fac)
            
            selected_loci = c()
            for(lam in cvfit$lambda) {{
                 coefs = coef(cvfit, s=lam)
                 # Check active mutations (indices 1 to ncol(x_mut))
                 # We ignore the rest (indices > ncol(x_mut) are CNA/Factors)
                 active_vars = rownames(coefs)[which(coefs != 0)]
                 active_loci = intersect(active_vars, colnames(x_mut))
                 if(length(active_loci) > 0) {{
                     selected_loci = active_loci
                     break 
                 }}
            }}
            if(length(selected_loci) == 0) selected_loci = colnames(x_mut)
            
            # --- FEATURE SELECTION ---
            # Start with lambda.min; if no loci selected, relax (smaller lambda) until >=1 locus enters.
            selected_loci = c()

            lambda_seq = cvfit$lambda
            lam_min = cvfit$lambda.min
            idx_min = which(lambda_seq == lam_min)[1]
            if(is.na(idx_min)) idx_min = 1

            get_active_loci = function(lam) {{
                coefs = coef(cvfit, s=lam)
                active_vars = rownames(coefs)[which(coefs != 0)]
                intersect(active_vars, colnames(x_mut))
            }}

            selected_loci = get_active_loci(lam_min)
            if(length(selected_loci) == 0) {{
                if(idx_min < length(lambda_seq)) {{
                    for(j in (idx_min+1):length(lambda_seq)) {{
                        selected_loci = get_active_loci(lambda_seq[j])
                        if(length(selected_loci) > 0) break
                    }}
                }}
            }}
            if(length(selected_loci) == 0) selected_loci = colnames(x_mut)
            
            # --- ANOVA TESTING ---
            # Null Model: CNA + Factors (No Mutations)
            df_null = data.frame(y, cna_vec, factors)
            
            # Alt Model: CNA + Factors + Selected Mutations
            df_alt = data.frame(y, cna_vec, factors, x_mut[, selected_loci, drop=FALSE])
            
            fit_null = lm(y ~ ., data=df_null)
            fit_alt = lm(y ~ ., data=df_alt)
            
            anv = anova(fit_null, fit_alt)
            p_val = anv$`Pr(>F)`[2]
            
            if(!is.na(p_val)) {{
                res_row = data.frame(Gene=g, P=p_val, Loci=paste(selected_loci, collapse=","))
                results = rbind(results, res_row)
                # --- PER-LOCUS p-values (from final model coefficients) ---
                ct = summary(fit_alt)$coefficients
                for(loc in selected_loci) {{
                    rn = loc
                    if(!(rn %in% rownames(ct))) {{
                        rn2 = make.names(loc)
                        if(rn2 %in% rownames(ct)) rn = rn2 else next
                    }}
                    coef_val = ct[rn, "Estimate"]
                    p_loc = ct[rn, "Pr(>|t|)"]
                    if(!is.na(p_loc)) {{
                        results_loci = rbind(results_loci,
                                             data.frame(Gene=g, Locus=loc, Coef=coef_val, P=p_loc, GeneP=p_val,
                                                        stringsAsFactors=FALSE))
                    }}
                }}
            }}
        }}, error=function(e) print(e))
    }}
    
    if(nrow(results) > 0) {{
        tryCatch({{
            qobj = qvalue(results$P)
            results$Q = qobj$qvalues
        }}, error=function(e) {{
            results$Q = p.adjust(results$P, method="BH")
        }})
        write.table(results, "{args.out_prefix}_all.txt", sep="\t", row.names=FALSE, quote=FALSE)
        sig = results[results$Q <= {args.fdr_threshold}, ]
        write.table(sig, "{args.out_prefix}_significant.txt", sep="\t", row.names=FALSE, quote=FALSE)
        # Locus-level outputs (new; required for the paper's "map back to loci" step)
        if(nrow(results_loci) > 0) {{
            write.table(results_loci, "{args.out_prefix}_loci_all.txt", sep="\\t", row.names=FALSE, quote=FALSE)

            if(nrow(sig) > 0) {{
                pcut = max(sig$P) + 1e-5
                sig_loci = results_loci[results_loci$Gene %in% sig$Gene & results_loci$P <= pcut, ]
                write.table(sig_loci, "{args.out_prefix}_loci_significant.txt", sep="\\t", row.names=FALSE, quote=FALSE)
            }}
        }}
    }}
    """
    run_r_script(eqtl_script, "run_eqtl_stats.R")
    print(f"[INFO] Analysis Complete. Results written to {args.out_prefix}_significant.txt")

if __name__ == "__main__":
    main()
