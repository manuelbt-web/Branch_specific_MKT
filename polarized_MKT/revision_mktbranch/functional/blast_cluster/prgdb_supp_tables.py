"""Supplementary LaTeX tables of PRGdb best hits (filters 65 % identity / 70 % coverage; v2 cluster BLAST + previous web hits).
Hit species from unambiguous gene-ID prefixes (PRGdb 3.0 FASTA headers carry no species); previous web hits keep their recorded species.
Writes ../prgdb_supplementary_tables_revised.tex. Run from functional/."""
import csv, re
B = chr(92)  # backslash
PFX = [('Traes_', 'Triticum aestivum'), ('TRIUR3_', 'Triticum urartu'), ('EMT', 'Aegilops tauschii'), ('LOC_Os', 'Oryza sativa'),
       ('ORGLA', 'Oryza glaberrima'), ('OPUNC', 'Oryza punctata'), ('Sevir.', 'Setaria viridis'), ('Lus', 'Linum usitatissimum'),
       ('MDP', 'Malus domestica'), ('Zosma', 'Zostera marina'), ('GSMUA_', 'Musa acuminata'), ('evm.model.supercontig', 'Carica papaya')]
OLD = {'EVM0007799.1': ('Traes_4AL_AEEF11733.2', 'Triticum aestivum')}
tex = lambda s: s.replace('_', B + '_')
blue = lambda s: B + 'textcolor{blue}{' + s + '}'
EOL = ' ' + B + B
blocks = []
for sp, lab, cap in (('speltoides', 'tab:speltoides_prgdb', 'Ae. speltoides'), ('mutica', 'tab:mutica_prgdb', 'Ae. mutica')):
    rows = [r for r in csv.DictReader(open('immunity/results/prgdb_final_65_70_v2.tsv'), delimiter='\t') if r['species'] == sp]
    L = []
    for r in rows:
        if r['gene'] in OLD:
            name, spe = OLD[r['gene']]
        else:
            name = re.sub(r'^\d+_', '', r['subject'])
            spe = next((s for p, s in PFX if name.startswith(p)), '')
        spe_t = B + 'textit{' + spe + '}' if spe else 'not recorded'
        L.append(' & '.join(blue(x) for x in (tex(r['gene']), tex(name), spe_t, f"{float(r['identity']):.2f}", f"{float(r['qcov']):.1f}")) + EOL)
        print(sp, r['gene'], name, spe or 'NOT RECORDED', r['identity'], r['qcov'], r['source'])
    head = ' & '.join([B + 'textbf{Gene ID}', B + 'textbf{Gene name}', B + 'textbf{Species}', B + 'textbf{Identity (' + B + '%)}',
                       blue(B + 'textbf{Coverage (' + B + '%)}')]) + EOL
    foot = ('For each gene, PRGdb matches include the gene name, source species, and identity percentage' +
            blue(', and the percentage of the candidate protein covered by the alignment (filters: E-value $' + B + 'le 10^{-5}$, identity $' + B +
                 'ge 65' + B + '%$, coverage $' + B + 'ge 70' + B + '%$, alignment $' + B + 'ge 50$ amino acids). Species are given when the gene identifier unambiguously identifies the source proteome') + '.')
    blocks.append('\n'.join([B + 'begin{table*}[htbp]', B + 'centering', B + 'captionsetup{justification=justified,singlelinecheck=false}',
        B + 'caption{Best BLAST hits of ' + B + 'textit{' + cap + '} candidate genes against the PRGdb database.}', B + 'label{' + lab + '}', B + 'small',
        B + 'setlength{' + B + 'tabcolsep}{4pt}', B + 'resizebox{' + B + 'textwidth}{!}{%', B + 'begin{tabular}{lllcc}', B + 'toprule', head, B + 'midrule',
        *L, B + 'bottomrule', B + 'end{tabular}%', '}', B + 'vspace{0.6em}', '', B + 'noindent' + B + 'begin{minipage}{' + B + 'textwidth}', B + 'footnotesize',
        foot, B + 'end{minipage}', B + 'end{table*}']))
open('../prgdb_supplementary_tables_revised.tex', 'w', encoding='utf-8', newline='\n').write(
    '% PRGdb supplementary tables (mktbranch candidates; all rows changed = blue). Source: functional/immunity/results/prgdb_final_65_70_v2.tsv\n'
    + ('\n\n' + B + 'clearpage\n\n').join(blocks) + '\n')
