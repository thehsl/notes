#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// ----------
// Parameters
// ----------
params.cds_dir      = "./cds_files"
params.orthogroups  = "SCOG.txt"
params.species_tree = "SpeciesTree_rooted_node_labels.txt"
params.ages         = "ages.txt"
params.outdir       = "./results"

env_packages = "bioconda::mafft conda-forge::python=3.13 conda-forge::perl"
mcmc_packages = "bioconda::paml"

// ----------
// Processes
// ----------

process EXTRACT_CDS {
    executor 'pbspro'
    cpus 2
    memory '4.GB'
    time '2h'
    conda env_packages

    input:
    path orthogroups
    path cds_files

    output:
    path "ortho_*.fasta"

    script:
    """
    cat << 'EOF' > extract.py
import sys, os

ortho_file = sys.argv[1]
work_dir = sys.argv[2]

with open(ortho_file, 'r') as f:
    lines = [line.strip() for line in f if line.strip()]

header = lines[0].split('\\t')
species_names = header[1:] 

seq_db = {}
for sp in species_names:
    seq_db[sp] = {}
    fa_path = None
    for ext in ['.fa', '.fasta', '.cds']:
        p = os.path.join(work_dir, sp + ext)
        if os.path.exists(p):
            fa_path = p
            break
    
    if fa_path:
        with open(fa_path, 'r') as f:
            curr_id = None
            curr_seq = []
            for line in f:
                if line.startswith('>'):
                    if curr_id:
                        seq_db[sp][curr_id] = "".join(curr_seq)
                    curr_id = line[1:].strip().split()[0]
                    curr_seq = []
                else:
                    curr_seq.append(line.strip())
            if curr_id:
                seq_db[sp][curr_id] = "".join(curr_seq)

for line in lines[1:]:
    parts = line.split('\\t') 
    og_id = parts[0]
    genes_per_species = parts[1:]
    
    extracted_buffer = []
    
    for i, sp in enumerate(species_names):
        if i < len(genes_per_species):
            cell_content = genes_per_species[i].strip()
            if cell_content:
                individual_ids = [gid.strip() for gid in cell_content.split(',')]
                
                for g_id in individual_ids:
                    if sp in seq_db and g_id in seq_db[sp]:
                        header_line = ">{}_{}\\n".format(sp, g_id)
                        seq_line = "{}\\n".format(seq_db[sp][g_id])
                        extracted_buffer.append(header_line + seq_line)

    if len(extracted_buffer) >= 2:
        with open("ortho_{}.fasta".format(og_id), 'w') as out_f:
            out_f.writelines(extracted_buffer)
EOF

    python3 extract.py $orthogroups .
    """
}

process ALIGN_SEQS {
    executor 'pbspro'
    cpus 8
    memory '16.GB'
    time '4h'
    conda env_packages
    maxForks 12

    input:
    path unaligned_fasta

    output:
    path "${unaligned_fasta.baseName}_aligned.fasta"

    script:
    """
    mafft --thread ${task.cpus} --auto $unaligned_fasta > ${unaligned_fasta.baseName}_aligned.fasta
    """
}

process CONCAT_PHYLIP {
    executor 'pbspro'
    cpus 16
    memory '240.GB'
    time '12h'
    conda env_packages
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    path aligned_fastas

    output:
    path "supermatrix.phy"
    path "partitions.txt"

    script:
    """
    cat << 'EOF' > concat.py
import glob
from collections import defaultdict

files = sorted(glob.glob("*_aligned.fasta"))

supermatrix = defaultdict(str)
partitions = []
current_pos = 1
all_species = set()

for f in files:
    with open(f) as fh:
        for line in fh:
            if line.startswith(">"):
                sp = line[1:].strip().split("_")[0]
                all_species.add(sp)

all_species = sorted(all_species)

for f in files:
    seqs = {}

    with open(f) as fh:
        sp = None
        seq = []
        for line in fh:
            if line.startswith(">"):
                if sp:
                    seq_str = "".join(seq)
                    if sp in seqs:
                        if len(seq_str) > len(seqs[sp]):
                            seqs[sp] = seq_str
                    else:
                        seqs[sp] = seq_str

                sp = line[1:].strip().split("_")[0]
                seq = []
            else:
                seq.append(line.strip())

        if sp:
            seq_str = "".join(seq)
            if sp in seqs:
                if len(seq_str) > len(seqs[sp]):
                    seqs[sp] = seq_str
            else:
                seqs[sp] = seq_str

    length = len(next(iter(seqs.values()))) if seqs else 0

    for sp in all_species:
        if sp in seqs:
            supermatrix[sp] += seqs[sp]
        else:
            supermatrix[sp] += "-" * length

    end = current_pos + length - 1
    partitions.append(f"{f} = {current_pos}-{end}")
    current_pos = end + 1

n_taxa = len(all_species)
aln_len = len(next(iter(supermatrix.values())))

with open("supermatrix.phy", "w") as out:
    out.write(f"{n_taxa} {aln_len}\\n")
    for sp in all_species:
        out.write(f"{sp.ljust(20)} {supermatrix[sp]}\\n")

with open("partitions.txt", "w") as p:
    for line in partitions:
        p.write(line + "\\n")
EOF

    python3 concat.py
    """
}

process PREPARE_TREE {
    executor 'local'
    conda env_packages
    publishDir "${params.outdir}/tree", mode: 'copy'

    input:
    path species_tree
    path ages

    output:
    path "calibrated.nwk"

    script:
    """
    cat << 'EOF' > add_calibrations.py
import sys, re

with open(sys.argv[1], 'r') as f:
    tree_str = f.read().strip()
    tree_str = re.sub(r':[0-9.]+', '', tree_str)

calibrations = []
with open(sys.argv[2], 'r') as f:
    for line in f:
        if not line.strip(): continue
        parts = line.strip().split()
        if len(parts) >= 3:
            calibrations.append((parts[0], parts[1], parts[2]))

num_calibrations = len(calibrations)

calibrations.sort(key=lambda x: len(x[0]), reverse=True)

for node_name, min_age, max_age in calibrations:
    pattern = r'(?<![A-Za-z0-9])' + re.escape(node_name) + r'(?![A-Za-z0-9])'
    replacement = f"'B({min_age}, {max_age})'"
    tree_str = re.sub(pattern, replacement, tree_str)

if not tree_str.endswith(';'):
    tree_str += ';'

tips_count = tree_str.count(',') + 1 - num_calibrations

with open("calibrated.nwk", 'w') as f:
    f.write(f"{tips_count} 1\\n")
    f.write(tree_str)
EOF

    python3 add_calibrations.py $species_tree $ages
    """
}


process MCMCTREE_HESSIAN {
    executor 'pbspro'
    cpus 8
    memory '64.GB'
    time '24h'
    conda mcmc_packages
    stageInMode 'copy'
    publishDir "${params.outdir}/mcmctree_step1", mode: 'copy'

    input:
    path supermatrix
    path calibrated_tree

    output:
    path "out.BV"

    script:
    def seq  = supermatrix
    def tree = calibrated_tree
    """
    cat > mcmctree.ctl <<EOF
seqfile = ${seq}
treefile = ${tree}
outfile = out.txt
ndata = 1
seqtype = 0
usedata = 3
clock = 2
model = 4
alpha = 0.5
ncatG = 5
cleandata = 0
BDparas = 1 1 0.1 M
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = 2 20 1
sigma2_gamma = 1 10 1
print = 1
burnin = 2000
sampfreq = 10
nsample = 20000
EOF
    mcmctree mcmctree.ctl
    """
}

process MCMCTREE_MCMC {
    executor 'pbspro'
    cpus 8
    memory '64.GB'
    time '72h'
    conda mcmc_packages
    stageInMode 'copy'
    publishDir "${params.outdir}/mcmctree_final", mode: 'copy'

    input:
    path supermatrix
    path calibrated_tree
    path in_BV

    output:
    path "FigTree.tre"
    path "dated_tree.nwk"
    path "dated_tree_iTOL.nwk"
    path "mcmc.txt"

    script:
    def seq  = supermatrix
    def tree = calibrated_tree
    """
    cp ${in_BV} in.BV

    cat > mcmctree.ctl <<EOF
seqfile = ${seq}
treefile = ${tree}
outfile = out.txt
ndata = 1
seqtype = 0
usedata = 2 in.BV
clock = 2
model = 4
alpha = 0.5
ncatG = 5
cleandata = 0
BDparas = 1 1 0.1 M
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = 2 20 1
sigma2_gamma = 1 10 1
print = 1
burnin = 2000
sampfreq = 10
nsample = 20000
EOF

    mcmctree mcmctree.ctl

    grep "UTREE 1 =" FigTree.tre | sed 's/UTREE 1 = //' > dated_tree.nwk

    sed 's/\\[&[^\\]]*\\]//g' dated_tree.nwk | tr -d ' ' > dated_tree_iTOL.nwk
    """
}

// ----------
// Workflow
// ----------

workflow {
    cds_files_ch    = Channel.fromPath("${params.cds_dir}/*").collect()
    orthogroups_ch  = Channel.fromPath(params.orthogroups)
    species_tree_ch = Channel.fromPath(params.species_tree)
    ages_ch         = Channel.fromPath(params.ages)

    unaligned_fastas = EXTRACT_CDS(orthogroups_ch, cds_files_ch)
    aligned_fastas   = ALIGN_SEQS(unaligned_fastas.flatten())
    def (supermatrix_ch, partitions_ch) = CONCAT_PHYLIP(aligned_fastas.collect())
    calibrated_tree_ch = PREPARE_TREE(species_tree_ch, ages_ch)

    hessian_out = MCMCTREE_HESSIAN(
        supermatrix_ch.first(), 
        calibrated_tree_ch.first()
    )

    MCMCTREE_MCMC(
        supermatrix_ch.first(),
        calibrated_tree_ch.first(),
        hessian_out
    )
}
