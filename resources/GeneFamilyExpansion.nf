#!/usr/bin/env nextflow
nextflow.enable.dsl=2

//=====================
//------Parameter------
//=====================

params.input_tree = "FigTree.tre"
params.input_OG = "Orthogroups.tsv"
params.outdir = "results"

FormTree_packages = "python=3.13 biopython"
FormOG_packages = "python=3.13 pandas"
GetEXP_packages = "python=3.13 cafe"

//=====================
//-------Process-------
//=====================

process FormatTree {
    executor 'pbspro'
    cpus 8
    memory '16.GB'
    time '1h'
    conda FormTree_packages

    publishDir "${params.outdir}", mode: 'copy'

    input:
    path input_tree

    output:
    path "StandardTree.nwk"

    script: 
    """
    cat << 'PYEOF' > convert_tree.py

    import sys, re, io
    from Bio import Phylo

    input_file = sys.argv[1]
    tree = Phylo.read(input_file, "nexus")
    string_io = io.StringIO()
    Phylo.write(tree, string_io, "newick")
    newick_string = string_io.getvalue()

    clean_newick = re.sub(r'\\[.*?\\]', '', newick_string)
    clean_newick = re.sub(r':0\\.0+;', ';', clean_newick)
    clean_newick = re.sub(r'\\s+', '', clean_newick)

    with open("StandardTree.nwk", "w") as f:
        f.write(clean_newick.strip())

    PYEOF
    python3 convert_tree.py ${input_tree}
    """
}

process FormatOrtho {
    executor 'pbspro'
    cpus 8
    memory '16.GB'
    time '2h'
    conda FormOG_packages
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path input_OG

    output:
    tuple path("OG.tsv"), path("large_OG.tsv"), path("single_copy_OG.tsv")

    script:
    """
    python3 - ${input_OG} <<'PYEOF'
import sys
import pandas as pd

df = pd.read_csv(sys.argv[1], sep='\\t')
df.columns = [col.strip() for col in df.columns]

og_col = df.columns[0]
species_cols = df.columns[1:]
clean_species_names = [col.replace('_annevo', '').strip() for col in species_cols]

cafe_data = []
large_cafe_data = []
single_copy_data = []

for _, row in df.iterrows():
    og_id = str(row[og_col]).strip()
    counts = []

    for col in species_cols:
        cell = row[col]
        if pd.isna(cell) or str(cell).strip() == '':
            counts.append(0)
        else:
            gene_list = [g.strip() for g in str(cell).split(',') if g.strip()]
            counts.append(len(gene_list))

    total_genes = sum(counts)
    if total_genes == 0:
        continue
    if all(c == 1 for c in counts):
        single_copy_data.append(['(single_copy)', og_id] + counts)
        continue
    if max(counts) >= 100:
        large_cafe_data.append(['(large)', og_id] + counts)
    else:
        cafe_data.append(['(null)', og_id] + counts)
        
output_df = pd.DataFrame(cafe_data, columns=['Desc'] + [og_col] + list(clean_species_names))
output_df.to_csv('OG.tsv', sep='\\t', index=False)

if single_copy_data:
    single_copy_df = pd.DataFrame(single_copy_data, columns=['Desc'] + [og_col] + list(clean_species_names))
    single_copy_df.to_csv('single_copy_OG.tsv', sep='\\t', index=False)
else:
    open('single_copy_OG.tsv', 'w').close()

if large_cafe_data:
    large_df = pd.DataFrame(large_cafe_data, columns=['Desc'] + [og_col] + list(clean_species_names))
    large_df.to_csv('large_OG.tsv', sep='\\t', index=False)
else:
    open('large_OG.tsv', 'w').close()
PYEOF
    """
}

process GetLambda {
    executor 'pbspro'
    cpus 8
    memory '32.GB'
    time '4h'
    conda GetEXP_packages
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path tree_nwk
    path og_tsv

    output:
    path "BaseCafe", emit: cafe_dir
    path "BaseCafe/Base_results.txt", emit: lambda_file

    script:
    """
    cafe5 -i ${og_tsv} -t ${tree_nwk} -c 32 -o BaseCafe
    """
}

process EstimateLargeOG {
    executor 'pbspro'
    cpus 8
    memory '32.GB'
    time '4h'
    conda GetEXP_packages
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path tree_nwk
    path large_og_tsv
    path lambda_file

    output:
    path "LargeCafe", emit: cafe_dir

    script:
    """
    LAMBDA=\$(grep "Lambda:" ${lambda_file} | awk '{print \$2}')
    cafe5 -i ${large_og_tsv} -t ${tree_nwk} -l \$LAMBDA -c 32 -o LargeCafe
    """
}

process WriteCAFEfig {
    executor 'pbspro'
    cpus 1
    memory '4.GB'
    time '10m'
    publishDir "${params.outdir}", mode: 'copy'

    output:
    path "CAFE_fig.py"

    script:
    '''
    cat << PYEOF > CAFE_fig.py
#!/usr/bin/env python3
from __future__ import print_function
import ete3
import re
import os
import shutil
import copy
import math
from base64 import b16encode

try:
    input = raw_input
except NameError:
    pass

def is_valid_format(line):
    values = line.strip().split('\\t')
    if len(values) != 4:
        return False
    try:
        float(values[2])
    except ValueError:
        return False
    fam_tree, pvalue_tree = values[1], values[3]
    if not fam_tree.startswith('('):
        return False
    if not pvalue_tree.startswith('(') or not pvalue_tree.endswith(')'):
        return False
    return True

def get_pvalue_asterisks(node):
    try:
        p = float(node.pvalue)
    except (TypeError, AttributeError):
        return ''
    if p <= 0.0001:
        return '***'
    if p <= 0.001:
        return '**'
    if p <= 0.01:
        return '*'
    elif p <= 0.05:
        return '.'
    else:
        return ''

def to_rgb(v_abs, min_v, max_v):
    if min_v == max_v:
        hex_color = "#A9A9A9"
    else:
        v = (v_abs - min_v) / (max_v - min_v)
        red = round(255 * v)
        blue = round(255 * (1 - v))
        rgb_triplet = (red, 0, blue)
        hex_color = '#' + b16encode(bytes(rgb_triplet)).decode()
    return hex_color

class CAFE_fig():
    def __init__(self, report_cafe, families, clades, pb, pf,
                 dump, gfx_output_format, count_all_expansions):
        self.graphics_options = {
            '+': '#4dac26',
            '=': '#696969',
            '-': '#d01c8b',
            'pixels_per_mya': 1000.0,
            'opacity': 1.0,
            'scale': 1.0,
        }
        self.count_all_expansions = count_all_expansions
        self.branch_p_cutoff = pb
        self.family_p_cutoff = pf
        self.report_path = report_cafe
        self.prepare_pdf_dump(dump, gfx_format=gfx_output_format)
        self.parse_tree()
        if clades:
            self.get_clades_of_interest(clades)
        if families:
            self.families_of_interest = set(families)

    def prepare_pdf_dump(self, dir_path, gfx_format='pdf'):
        self.gfx_format = '.' + gfx_format.lstrip('.')
        if self.gfx_format not in ('.svg', '.pdf', '.png'):
            raise Exception('graphics output format must be one of [svg|pdf|png]')
        if dir_path:
            if os.path.isdir(dir_path):
                shutil.rmtree(dir_path)
            os.mkdir(dir_path)
            self.out_dir = os.path.abspath(dir_path)
            fam_dir = os.path.join(dir_path, 'families')
            os.mkdir(fam_dir)
            self.out_dir_families = os.path.abspath(fam_dir)
            self.dump = True
        else:
            self.dump = False

    def parse_tree(self):
        print('Parsing CAFE report...', end='\\r')
        self.multi_lambda = False
        with open(self.report_path, 'r') as report:
            for line in report:
                if line.startswith('Tree:'):
                    self.parse_phylo_tree(line)
                if line.startswith('Lambda:'):
                    self.parse_lambdas(line)
                if line.startswith('Lambda tree:'):
                    self.parse_lambda_tree(line)
                    self.multi_lambda = True
                if line.startswith('# IDs of nodes:'):
                    self.parse_node_num_tree(line)
                if line.startswith('# Output format for: '):
                    self.cafe_node_id_order = [int(i) for i in re.findall(r'\\d+', line)]
                if line.startswith('Average Expansion'):
                    self.parse_fam_size_summary_tree(line, 'avg_expansion')
                if line.startswith('Expansion') or line.startswith('nExpansion'):
                    self.parse_fam_size_summary_tree(line, 'expansion')
                if line.startswith('Remain') or line.startswith('nRemain'):
                    self.parse_fam_size_summary_tree(line, 'remain')
                if line.startswith('Decrease') or line.startswith('nDecrease'):
                    self.parse_fam_size_summary_tree(line, 'decrease')
                if line.startswith("'ID'"):
                    break
        for family in self:
            if family.pvalue > self.family_p_cutoff:
                continue
            family.get_tree_with_famsizes()
            for node, fam_tree_node in zip(self.tree.traverse(), family.tree.traverse()):
                if not fam_tree_node.event:
                    continue
                if fam_tree_node.event == '+':
                    node.sig_expansions += 1
                elif fam_tree_node.event == '-':
                    node.sig_contractions += 1
        print('Parsing CAFE report... done!')

    def parse_fam_size_summary_tree(self, line, node_attr_name):
        node_fam_sizes = [float(size) for size in re.findall(r'[\\d\\.-]+', line)]
        for node_id, node_size in zip(self.cafe_node_id_order, node_fam_sizes):
            nodes = self.tree.search_nodes(id=node_id)
            assert len(nodes) == 1
            setattr(nodes[0], node_attr_name, node_size)

    def parse_phylo_tree(self, line):
        newick = line[5:].strip() + ';'
        self.tree = ete3.Tree(newick)
        for node in self.tree.traverse():
            node.sig_expansions = 0
            node.sig_contractions = 0

    def parse_lambdas(self, line):
        self.lambdas = {}
        for i, lambda_str in enumerate(line.split()[1:]):
            self.lambdas[i + 1] = float(lambda_str)
        self.lambda_colors = {}
        max_l = math.log(max(self.lambdas.values()))
        min_l = math.log(min(self.lambdas.values()))
        for i, lambda_ in self.lambdas.items():
            self.lambda_colors[i] = to_rgb(math.log(lambda_), min_l, max_l)

    def parse_lambda_tree(self, line):
        lambda_nwk = line[12:].strip() + ';'
        lambda_tree = ete3.Tree(lambda_nwk)
        for node, lambda_node in zip(self.tree.traverse(), lambda_tree.traverse()):
            if lambda_node.name:
                node.lambda_group = int(lambda_node.name)
            else:
                node.lambda_group = int(lambda_node.support)

    def parse_node_num_tree(self, line):
        num_nwk = line[15:].strip() + ';'
        num_tree = ete3.Tree(num_nwk.replace('<', ' ').replace('>', ''))
        for node, num_node in zip(self.tree.traverse(), num_tree.traverse()):
            if num_node.name:
                node.id = int(num_node.name.split()[-1])
            else:
                node.id = int(num_node.support)

    def summary_tree(self):
        def fam_size_piechart_layout(node):
            if not node.is_root():
                if self.count_all_expansions:
                    n_exp = node.expansion
                    n_con = node.decrease
                else:
                    n_exp = node.sig_expansions
                    n_con = node.sig_expansions
                circle_color = self.lambda_colors[node.lambda_group] if hasattr(self, 'lambda_colors') else "blue"
                exp_cnt_txt = ete3.TextFace('+{} -{}\\n'.format(int(n_exp), int(n_con)), fsize=6, fgcolor=circle_color)
                pos = 'aligned' if node.is_leaf() else 'float'
                ete3.faces.add_face_to_node(exp_cnt_txt, node, 1, position=pos)
                scale_factor = 1 + node.avg_expansion
                avg_exp = '{:+}'.format(round(node.avg_expansion, 2))
                circle = ete3.CircleFace(radius=9 * scale_factor, color=circle_color,
                                         label={'text': avg_exp, 'color': 'white', 'fontsize': 3 + (2.25*scale_factor)})
                circle.opacity = self.graphics_options['opacity']
                ete3.faces.add_face_to_node(circle, node, 2, position='float')
            nstyle = ete3.NodeStyle()
            nstyle['size'] = 0
            node.set_style(nstyle)
        ts = ete3.TreeStyle()
        ts.title.add_face(ete3.TextFace('Family expansions and contractions', fsize=8), column=0)
        ts.scale = self.graphics_options['pixels_per_mya']
        ts.layout_fn = fam_size_piechart_layout
        self.show_or_dump_tree(tree_obj=self.tree, tree_style=ts, fname='summary')

    def __iter__(self):
        with open(self.report_path, 'r') as report:
            for line in report:
                if is_valid_format(line):
                    yield Family(line, self)

    def show_or_dump_tree(self, tree_obj, tree_style, fname, is_family=False):
        if self.dump:
            out_dir = self.out_dir_families if is_family else self.out_dir
            out_path = os.path.join(out_dir, fname + self.gfx_format)
            print('\\tWriting', os.path.relpath(out_path))
            tree_obj.render(out_path, tree_style=tree_style)

class Family():
    def __init__(self, txtline, cafe_fig_instance):
        values = txtline.strip().split()
        self.name = values[0]
        self.nwk_famsize_str = values[1].replace(')_', ')') + ';'
        self.pvalue = float(values[2])
        self.branch_pvalue_str = values[3]
        self.c = cafe_fig_instance

    def get_tree_with_famsizes(self):
        self.fam_sizes = []
        size_tree = ete3.Tree(self.nwk_famsize_str)
        self.tree = copy.deepcopy(self.c.tree)
        for node, size_tree_node in zip(self.tree.traverse(), size_tree.traverse()):
            if size_tree_node.is_leaf():
                node.fam_size = int(size_tree_node.name.split('_')[1])
            else:
                node.fam_size = int(size_tree_node.support)
            self.fam_sizes.append(node.fam_size)
            node.event = None
        node_pvalues = re.findall(r'[\\d\\.]+|-', self.branch_pvalue_str)
        for node_id, node_size in zip(self.c.cafe_node_id_order, node_pvalues):
            nodes = self.tree.search_nodes(id=node_id)
            assert len(nodes) == 1
            node = nodes[0]
            if node_size == '-' or self.pvalue > self.c.family_p_cutoff:
                node.pvalue = None
            else:
                node.pvalue = float(node_size)
                if node.pvalue <= self.c.branch_p_cutoff:
                    if node.fam_size > node.up.fam_size:
                        node.event = '+'
                    elif node.fam_size < node.up.fam_size:
                        node.event = '-'

def main(report_cafe, families=None, clades=None, pb=0.05, pf=0.05,
         dump=None, gfx_output_format='pdf', count_all_expansions=True):
    c = CAFE_fig(report_cafe, families, clades, pb, pf, dump, gfx_output_format, count_all_expansions)
    c.summary_tree()
    for family in c:
        if family.pvalue > c.family_p_cutoff:
            continue
        family.get_tree_with_famsizes()
        c.show_fam_size_tree(family)

if __name__ == '__main__':
    import sys
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('report_cafe')
    parser.add_argument('-d', '--dump', default=None)
    parser.add_argument('-g', '--gfx_output_format', default='pdf')
    parser.add_argument('--count_all_expansions', action='store_true')
    args = parser.parse_args()
    main(report_cafe=args.report_cafe, dump=args.dump,
         gfx_output_format=args.gfx_output_format,
         count_all_expansions=args.count_all_expansions)
PYEOF
    '''
}

process DrawCafe {
    executor 'pbspro'
    cpus 4
    memory '16.GB'
    time '2h'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path cafe_dir
    path cafe_fig_script

    output:
    path "${cafe_dir}_fig"

    script:
    """
    export QT_QPA_PLATFORM=offscreen
    if [ -f "${cafe_dir}/Base_report.cafe" ]; then
        python3 ${cafe_fig_script} ${cafe_dir}/Base_report.cafe \\
            -d ${cafe_dir}_fig \\
            -g pdf \\
            --count_all_expansions
    else
        mkdir -p ${cafe_dir}_fig
        echo "Base_report.cafe not found, skipped" > ${cafe_dir}_fig/skipped.txt
    fi
    """
}

process GetFamilyID {
    executor 'pbspro'
    cpus 4
    memory '16.GB'
    time '1h'
    conda FormOG_packages
    publishDir "${params.outdir}/FamilyID", mode: 'copy', saveAs: { filename -> "${cafe_dir}/${filename}" }

    input:
    path cafe_dir

    output:
    path "*.txt", optional: true
    script:
    """
    python3 - ${cafe_dir} <<'PYEOF'
import sys
import pandas as pd
import os

cafe_dir = sys.argv[1]
report_path = os.path.join(cafe_dir, "Base_report.cafe")
if not os.path.exists(report_path):
    sys.exit(0)

change_df = pd.read_csv(os.path.join(cafe_dir, "Base_change.tab"), sep='\\t')
family_results = pd.read_csv(os.path.join(cafe_dir, "Base_family_results.txt"), sep='\\t')

sig_ogs = set(family_results[family_results['Significant at 0.05'] == 'y']['#FamilyID'])
non_sig_ogs = set(family_results[family_results['Significant at 0.05'] == 'n']['#FamilyID'])

node_cols = [col for col in change_df.columns if col != 'FamilyID']

for node in node_cols:
    node_name = node.replace('<', '').replace('>', '')
    expanded = set(change_df[change_df[node] > 0]['FamilyID'])
    contracted = set(change_df[change_df[node] < 0]['FamilyID'])
    sig_expanded = sorted(expanded.intersection(sig_ogs))
    non_sig_expanded = sorted(expanded.intersection(non_sig_ogs))
    sig_contracted = sorted(contracted.intersection(sig_ogs))
    non_sig_contracted = sorted(contracted.intersection(non_sig_ogs))
    for label, og_list in [
        ('sig_expanded', sig_expanded),
        ('non_sig_expanded', non_sig_expanded),
        ('sig_contracted', sig_contracted),
        ('non_sig_contracted', non_sig_contracted)
    ]:
        fname = f"node{node_name}_{label}.txt"
        with open(fname, 'w') as f:
            for og in og_list:
                f.write(f"{og}\\n")

PYEOF
    """
}

process GetNodeID {
    executor 'pbspro'
    cpus 1
    memory '4.GB'
    time '10m'
    publishDir "${params.outdir}/FamilyID", mode: 'copy', saveAs: { filename -> "${cafe_dir}/${filename}" }

    input:
    path cafe_dir

    output:
    path "TREEID.txt", optional: true

    script:
    """
    export QT_QPA_PLATFORM=offscreen
    python3 - ${cafe_dir} <<PYEOF
import sys, os, re
import ete3
cafe_dir = sys.argv[1]
report_path = os.path.join(cafe_dir, "Base_report.cafe")
if not os.path.exists(report_path):
    sys.exit(0)
with open(report_path, "r") as f:
    for line in f:
        if line.startswith("# IDs of nodes:"):
            node_tree = line.replace("# IDs of nodes:", "").strip()
            break
t = ete3.Tree(node_tree.replace("<", " ").replace(">", "") + ";")
ids = re.findall(r"\\)<(\\d+)>", node_tree)
internal_nodes = [n for n in t.traverse() if not n.is_leaf()]
for node, node_id in zip(internal_nodes, ids):
    node.name = node_id
with open("TREEID.txt", "w") as f:
    f.write("=== Internal Node -> Descendant Species ===\\n\\n")
    for node in t.traverse():
        if not node.is_leaf():
            node_id = node.name.strip() if node.name.strip() else "?"
            leaves = sorted([l.name.strip() for l in node.get_leaves()])
            f.write(f"Node {node_id}: {', '.join(leaves)}\\n")
PYEOF
    """
}

workflow {
    tree_ch = Channel.fromPath(params.input_tree)
    og_ch = Channel.fromPath(params.input_OG)

    FormatTree(tree_ch)
    FormatOrtho(og_ch)

    GetLambda(
        FormatTree.out,
        FormatOrtho.out.map { og, large, single -> og }
    )

    EstimateLargeOG(
        FormatTree.out,
        FormatOrtho.out.map { og, large, single -> large },
        GetLambda.out.lambda_file
    )

    WriteCAFEfig()

    cafe_dirs = GetLambda.out.cafe_dir.mix(EstimateLargeOG.out.cafe_dir)

    DrawCafe(
        cafe_dirs,
        WriteCAFEfig.out
    )

    GetFamilyID(cafe_dirs)
    GetNodeID(GetLambda.out.cafe_dir)
}
