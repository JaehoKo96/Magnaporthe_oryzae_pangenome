import os, sys, subprocess, glob
import pickle
import multiprocessing as mp
from collections import defaultdict

# Input Files
ODGI_BIN = "/home/programs/odgi/bin/odgi"
ORTHOFINDER_TSV = sys.argv[1]   #"Orthogroups.tsv"
GTF_DIR         = sys.argv[2]   #"gtfs"
GRAPH_DIR       = sys.argv[3]   # pangenome_graph_og
OUTPUT_DIR      = sys.argv[4]   # subgraph_og
GTF_CACHE_FILE  = sys.argv[5]   #"gtf_parsed_cache.pkl"
THREADS = 32
SV_LENGTH_CUTOFF = 50

CHR_MAPPING = {f"CM00123{i}.1":f"chr{i}" for i in range(1,8)}
GLOBAL_GTF_DB = {}
VALID_PATHS_PER_CHR = {} 

def format_path_name(isolate, chrom):
    return chrom

def reverse_complement(seq):
    return seq.translate(str.maketrans('ATGCatgc', 'TACGtacg'))[::-1]

# Preprocessing
def load_gtf_data(gtf_files):
    if os.path.exists(GTF_CACHE_FILE):
        with open(GTF_CACHE_FILE, 'rb') as f:
            return pickle.load(f)

    gtf_db = defaultdict(dict)
    for gtf_path in gtf_files:
        isolate = os.path.basename(gtf_path).split('.')[0]
        try:
            with open(gtf_path, 'r') as f:
                for line in f:
                    if line.startswith('#'): continue
                    parts = line.strip().split('\t')
                    if len(parts) < 9: continue
                    feature = parts[2]
                    if feature not in ['gene', 'transcript', 'mRNA', 'exon', 'CDS']: continue
                    
                    chrom = parts[0]
                    start, end = int(parts[3]), int(parts[4])
                    base_chrom = chrom[len(isolate)+1:] if chrom.startswith(f"{isolate}_") else chrom

                    possible_ids = set()
                    for attr in parts[8].split(';'):
                        if 'id' in attr.lower(): 
                            val = attr.split('"')[1] if '"' in attr else attr.strip().split()[-1]
                            possible_ids.add(val)
                            possible_ids.add(val.split('.')[0])
                            
                    for pid in possible_ids:
                        if pid not in gtf_db[isolate]:
                            gtf_db[isolate][pid] = {'chr':chrom, 'base_chrom':base_chrom, 'start':start, 'end':end, 'exons':[]}
                        else:
                            if feature in ['gene', 'transcript', 'mRNA']:
                                gtf_db[isolate][pid]['start'] = min(gtf_db[isolate][pid]['start'], start)
                                gtf_db[isolate][pid]['end'] = max(gtf_db[isolate][pid]['end'], end)
                            elif feature in ['exon', 'CDS']:
                                gtf_db[isolate][pid]['exons'].append((start, end))
        except Exception:
            pass
            
    with open(GTF_CACHE_FILE, 'wb') as f:
        pickle.dump(dict(gtf_db), f)
    return dict(gtf_db)

def load_valid_graph_paths():
    valid_paths = {}
    for chr_name in set(CHR_MAPPING.values()):
        graph_file = os.path.join(GRAPH_DIR, f"{chr_name}.smoothxg.gfaffix.variants.og")
        if os.path.exists(graph_file):
            cmd = [ODGI_BIN, "paths", "-i", graph_file, "-L", "-t", "1"]
            res = subprocess.run(cmd, capture_output=True, text=True)
            valid_paths[chr_name] = set(res.stdout.splitlines())
    return valid_paths

# Extract Graph & GFA parsing
def process_single_og(og_data):
    og_name = og_data['og_name']
    genes = og_data['genes'] 
    
    try:
        chromosomes = set()
        target_info = {} 
        
        for isolate, gene_id in genes.items():
            gene_info = GLOBAL_GTF_DB.get(isolate, {}).get(gene_id) or GLOBAL_GTF_DB.get(isolate, {}).get(gene_id.split('.')[0])
            if not gene_info: continue 
            chromosomes.add(gene_info['base_chrom'])
            target_info[isolate] = gene_info
            
        if not chromosomes: return f"{og_name} - Skip: Gene coordinates not found."
        
        mapped_chr = CHR_MAPPING.get(chromosomes.pop())
        graph_file = os.path.join(GRAPH_DIR, f"{mapped_chr}.smoothxg.gfaffix.variants.og")
        valid_paths_for_graph = VALID_PATHS_PER_CHR.get(mapped_chr, set())
        
        og_out_dir = os.path.join(OUTPUT_DIR, og_name)
        os.makedirs(og_out_dir, exist_ok=True)
        
        # 1. Make BED file & Extract
        bed_file = os.path.join(og_out_dir, "extract_regions.bed")
        with open(bed_file, "w") as bf:
            for isolate, gene_info in target_info.items():
                path_name = format_path_name(isolate, gene_info['chr'])
                if path_name in valid_paths_for_graph:
                    bf.write(f"{path_name}\t{gene_info['start']}\t{gene_info['end']}\n")
                    
        subgraph_og = os.path.join(og_out_dir, "subgraph.og")
        extract_cmd = [ODGI_BIN, "extract", "-i", graph_file, "-b", bed_file, "-o", subgraph_og, "-t", "1"]
        subprocess.run(extract_cmd, capture_output=True, text=True, check=True)
        
        # 2. Convert OG2GFA
        subgraph_gfa = os.path.join(og_out_dir, "subgraph.gfa")
        view_cmd = [ODGI_BIN, "view", "-i", subgraph_og, "-g", "-t", "1"]
        with open(subgraph_gfa, "w") as gfa_out:
            subprocess.run(view_cmd, stdout=gfa_out, check=True)

        # Analysis
        node_seqs = {}
        path_nodes = {} # ex: {Mo_001_CM001231.1: ['1+','2-','4+',...], Mo_002_CM001231.1:['1+','3-','4+',...]}
        
        with open(subgraph_gfa, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if parts[0] == 'S':
                    node_seqs[parts[1]] = parts[2]
                elif parts[0] == 'P':
                    path_name = parts[1]
                    nodes = parts[2].split(',')
                    path_nodes[path_name] = nodes
                    
        gene_nodes = set()
        exon_nodes = set()
        
        # Identify Gene & Exon Regions
        for path_name, nodes_in_path in path_nodes.items():
            isolate = path_name.split('_')[0] + "_" + path_name.split('_')[1] if '_' in path_name else path_name
            if isolate not in target_info: continue
            
            gene_info = target_info[isolate]
            exons = gene_info['exons']
            current_pos = gene_info['start']
            
            for node_str in nodes_in_path:
                node_id = node_str[:-1] # Delete +,- in nodes
                gene_nodes.add(node_id)
                
                seq_len = len(node_seqs[node_id])
                node_start = current_pos
                node_end = current_pos + seq_len - 1
                
                # Check Overlap with Exon Region
                for ex_start, ex_end in exons:
                    if not (node_end < ex_start or node_start > ex_end):
                        exon_nodes.add(node_id)
                        break
                current_pos += seq_len
                
        sorted_gene_nodes = sorted(list(gene_nodes), key=lambda x: int(x))
        sorted_exon_nodes = sorted(list(exon_nodes), key=lambda x: int(x))
        
        with open(os.path.join(og_out_dir, "node_summary.txt"), "w") as f:
            f.write(f"Gene_Region_Nodes: {','.join(sorted_gene_nodes)}\n")
            f.write(f"Exon_Region_Nodes: {','.join(sorted_exon_nodes)}\n")

        # Find Bubbles (== SVs)
        all_paths = list(path_nodes.values())
        if all_paths:
            # Find Anchor (Core) Nodes
            paths_nodes_only = [[n[:-1] for n in p] for p in all_paths]
            common_nodes = set.intersection(*[set(p) for p in paths_nodes_only])
            
            # Sort Anchor
            ref_path = paths_nodes_only[0]
            anchors = [n for n in ref_path if n in common_nodes]
            
            bubble_count = 0
            for i in range(len(anchors) - 1):
                start_anchor = anchors[i]
                end_anchor = anchors[i+1]
                
                sequences = {}
                max_inner_len = 0
                is_valid_bubble = True
                
                for p_name, p_nodes in path_nodes.items():
                    p_nodes_clean = [n[:-1] for n in p_nodes]
                    try:
                        idx_start = p_nodes_clean.index(start_anchor)
                        idx_end = p_nodes_clean.index(end_anchor)
                        
                        if idx_start > idx_end:
                            idx_start, idx_end = idx_end, idx_start
                            
                        # Find Sequences between 2 Anchor Nodes
                        inner_nodes = p_nodes[idx_start+1:idx_end]
                        actual_seq = ""
                        for n in inner_nodes:
                            nid, ori = n[:-1], n[-1]
                            s = node_seqs[nid]
                            if ori == '-': s = reverse_complement(s)
                            actual_seq += s
                            
                        sequences[p_name] = actual_seq
                        max_inner_len = max(max_inner_len, len(actual_seq))
                    except ValueError:
                        is_valid_bubble = False
                        break
                        
                # max(Seq) - min(Seq) >= 50bp
                if is_valid_bubble and max_inner_len >= SV_LENGTH_CUTOFF:
                    bubble_count += 1
                    fasta_file = os.path.join(og_out_dir, f"bubble_{bubble_count}_nodes_{start_anchor}_to_{end_anchor}.fasta")
                    with open(fasta_file, "w") as f:
                        for p_name, seq in sequences.items():
                            header = p_name.split('_CM')[0] if '_CM' in p_name else p_name
                            f.write(f">{header}\n{seq if seq else '-'}\n")

        return f"{og_name} - Finished.}"

    except Exception as e:
        return f"{og_name} - Error: {str(e)}"

# main
def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    gtf_files = glob.glob(os.path.join(GTF_DIR, "*.chr.gtf"))
    
    global GLOBAL_GTF_DB, VALID_PATHS_PER_CHR
    GLOBAL_GTF_DB = load_gtf_data(gtf_files)
    VALID_PATHS_PER_CHR = load_valid_graph_paths()
    
    target_ogs = []
    with open(ORTHOFINDER_TSV, 'r') as f:
        header = f.readline().strip().split('\t')
        isolates = header[1:] 
        for line in f:
            parts = line.strip().split('\t')
            og_name = parts[0]

            valid_genes = {}
            if ',' in line:
                is_valid_og = True
            else:
                is_valid_og = False

            for i, genes_str in enumerate(parts[1:]):
                if not genes_str.strip():
                    continue

                if ',' in genes_str:
                    gene_list = [g.strip() for g in genes_str.split(',')]
                    base_genes = set([g.split('.')[0] for g in gene_list])
                    if len(base_genes) > 1:
                        is_valid_og = False                     # Exclude Paralogs
                        break
                    else:
                        valid_genes[isolates[i]] = gene_list[0] # Isoforms in 1 orthogroup : Choose representative
                else:
                    valid_genes[isolates[i]] = genes_str.strip()

            if is_valid_og:
                if 2 <= len(valid_genes) <= 265:                # Accessory genes
                    target_ogs.append({'og_name': og_name, 'genes': valid_genes})


    with mp.Pool(processes=THREADS) as pool:
        results = pool.map(process_single_og, target_ogs)
        
    for r in results:
        print(r)
    print("\nJob Finished.")

if __name__ == '__main__':
    main()
