from pathlib import Path
import warnings
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

warnings.filterwarnings('ignore', category=UserWarning)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / 'data'
PROCESSED_DIR = DATA_DIR / 'processed'
RAW_DIR = DATA_DIR / 'raw'
FIGURES_DIR = PROCESSED_DIR / 'figures'
CYTOSCAPE_DIR = PROCESSED_DIR / 'cytoscape'
NEO4J_DIR = PROCESSED_DIR / 'neo4j'

STEP3_DE_PATH = PROCESSED_DIR / 'step3_differential_expression.csv'
STEP3_VOLCANO_PATH = PROCESSED_DIR / 'step3_volcano_plot.png'
STEP3_PCA_PATH = PROCESSED_DIR / 'step3_pca_plot.png'
COUNTS_PATH = PROCESSED_DIR / 'counts_matrix.csv'
METADATA_PATH = PROCESSED_DIR / 'metadata.csv'
STEP4_SCORES_PATH = PROCESSED_DIR / 'step4_scored_nodes.csv'
STEP6_CORE_NODES_PATH = PROCESSED_DIR / 'step6_core_network_nodes.csv'
STEP6_CORE_EDGES_PATH = PROCESSED_DIR / 'step6_core_network_edges.csv'
STEP6_CORE_GRAPHML_PATH = PROCESSED_DIR / 'step6_core_network.graphml'
STEP7_DIR = PROCESSED_DIR / 'step7_enrichment'
STEP8_INTERACTIONS_PATH = PROCESSED_DIR / 'step8_drug_gene_interactions.csv'
TX2GENE_PATH = RAW_DIR / 'tx2gene.csv'

REFERENCE_GROUP = 'sensitive'
CASE_GROUP = 'resistant'
TOP_HEATMAP_GENES = 25
TOP_ENRICHMENT_TERMS = 12
TOP_DRUG_GENES = 20
TOP_DRUGS_PER_GENE = 5


def ensure_dirs():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    CYTOSCAPE_DIR.mkdir(parents=True, exist_ok=True)
    NEO4J_DIR.mkdir(parents=True, exist_ok=True)


def require_file(path: Path, label: str):
    if not path.exists():
        raise FileNotFoundError(f'No se encontró {label}: {path}')


def load_gene_symbol_map():
    require_file(TX2GENE_PATH, 'tx2gene.csv')
    df = pd.read_csv(TX2GENE_PATH)
    if not {'gene_id', 'gene_name'}.issubset(df.columns):
        raise ValueError("tx2gene.csv debe contener 'gene_id' y 'gene_name'")
    df = df[['gene_id', 'gene_name']].dropna().drop_duplicates(subset=['gene_id']).copy()
    return dict(zip(df['gene_id'].astype(str), df['gene_name'].astype(str)))


def copy_existing_figures():
    if STEP3_VOLCANO_PATH.exists():
        (FIGURES_DIR / '01_volcano_plot.png').write_bytes(STEP3_VOLCANO_PATH.read_bytes())
    if STEP3_PCA_PATH.exists():
        (FIGURES_DIR / '02_pca_plot.png').write_bytes(STEP3_PCA_PATH.read_bytes())


def plot_core_network(symbol_map):
    require_file(STEP6_CORE_EDGES_PATH, 'step6_core_network_edges.csv')
    edges_df = pd.read_csv(STEP6_CORE_EDGES_PATH)
    G = nx.Graph()
    for _, r in edges_df.iterrows():
        G.add_edge(str(r['gene1']), str(r['gene2']), weight=float(r.get('combined_score', 1.0) or 1.0))

    score_map = {}
    if STEP4_SCORES_PATH.exists():
        scores = pd.read_csv(STEP4_SCORES_PATH)
        if {'gene_id', 'score'}.issubset(scores.columns):
            score_map = dict(zip(scores['gene_id'].astype(str), scores['score'].astype(float)))

    plt.figure(figsize=(14, 11))
    pos = nx.spring_layout(G, seed=42, k=0.35)
    nx.draw_networkx_edges(G, pos, alpha=0.3, width=0.8)
    nx.draw_networkx_nodes(G, pos, node_size=[150 + score_map.get(n, 0.0) * 1800 for n in G.nodes()], alpha=0.9)
    nx.draw_networkx_labels(G, pos, labels={n: symbol_map.get(n, n) for n in G.nodes()}, font_size=7)
    plt.title('Core network (Step 6)')
    plt.axis('off')
    out = FIGURES_DIR / '03_core_network.png'
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches='tight')
    plt.close()
    return out


def _standardize_enrichment_table(df):
    term_col = next((c for c in ['Term', 'term_name', 'Gene_set', 'Pathway'] if c in df.columns), None)
    padj_col = next((c for c in ['Adjusted P-value', 'Adjusted P-value '] if c in df.columns), None)
    overlap_col = next((c for c in ['Overlap', 'Genes', 'Lead_genes'] if c in df.columns), None)
    if term_col is None or padj_col is None:
        raise ValueError('La tabla de enriquecimiento no contiene columnas esperadas')

    tmp = df.copy()
    tmp[padj_col] = pd.to_numeric(tmp[padj_col], errors='coerce')
    tmp = tmp.dropna(subset=[padj_col]).copy()
    tmp['minus_log10_padj'] = -np.log10(tmp[padj_col].clip(lower=1e-300))
    tmp['term_clean'] = tmp[term_col].astype(str).str.slice(0, 90)

    gene_count = []
    if overlap_col and overlap_col in tmp.columns:
        for v in tmp[overlap_col].astype(str):
            if '/' in v:
                try:
                    gene_count.append(int(v.split('/')[0]))
                    continue
                except Exception:
                    pass
            if ';' in v:
                gene_count.append(len([g for g in v.split(';') if g.strip()]))
            elif ',' in v:
                gene_count.append(len([g for g in v.split(',') if g.strip()]))
            else:
                gene_count.append(1)
    else:
        gene_count = [1] * len(tmp)

    tmp['gene_count'] = gene_count
    tmp['padj'] = tmp[padj_col]
    return tmp


def plot_enrichment():
    files = [
        STEP7_DIR / 'GO_Biological_Process_2023.csv',
        STEP7_DIR / 'KEGG_2021_Human.csv',
        STEP7_DIR / 'Reactome_2022.csv',
    ]
    outputs = []

    for idx, file_path in enumerate(files, start=4):
        if not file_path.exists():
            continue
        df = pd.read_csv(file_path)
        if df.empty:
            continue

        std = _standardize_enrichment_table(df).sort_values('padj', ascending=True).head(TOP_ENRICHMENT_TERMS).copy()
        std = std.sort_values('minus_log10_padj', ascending=True)

        plt.figure(figsize=(12, 7))
        plt.barh(std['term_clean'], std['minus_log10_padj'])
        plt.xlabel('-log10(adjusted p-value)')
        plt.ylabel('Term')
        plt.title(file_path.stem.replace('_', ' '))
        plt.tight_layout()
        out1 = FIGURES_DIR / f"{idx:02d}_{file_path.stem.lower()}_barplot.png"
        plt.savefig(out1, dpi=300, bbox_inches='tight')
        plt.close()
        outputs.append(out1)

        plt.figure(figsize=(12, 7))
        plt.scatter(std['minus_log10_padj'], std['term_clean'], s=std['gene_count'].clip(lower=1) * 60, alpha=0.8)
        plt.xlabel('-log10(adjusted p-value)')
        plt.ylabel('Term')
        plt.title(file_path.stem.replace('_', ' ') + ' dotplot')
        plt.tight_layout()
        out2 = FIGURES_DIR / f"{idx:02d}_{file_path.stem.lower()}_dotplot.png"
        plt.savefig(out2, dpi=300, bbox_inches='tight')
        plt.close()
        outputs.append(out2)

    return outputs


def plot_drug_gene_network():
    if not STEP8_INTERACTIONS_PATH.exists():
        return None
    df = pd.read_csv(STEP8_INTERACTIONS_PATH)
    if df.empty:
        return None

    counts = df.groupby('gene_symbol')['drug_name'].nunique().sort_values(ascending=False)
    selected_genes = counts.head(TOP_DRUG_GENES).index.tolist()
    sub = df[df['gene_symbol'].isin(selected_genes)].copy()
    sub['rank_within_gene'] = sub.groupby('gene_symbol')['interaction_score'].rank(method='first', ascending=False)
    sub = sub[sub['rank_within_gene'] <= TOP_DRUGS_PER_GENE].copy()

    G = nx.Graph()
    node_type = {}
    for _, row in sub.iterrows():
        gene = str(row['gene_symbol'])
        drug = str(row['drug_name'])
        if not gene or drug == 'nan':
            continue
        G.add_edge(gene, drug, weight=float(row.get('interaction_score', 1.0) or 1.0))
        node_type[gene] = 'gene'
        node_type[drug] = 'drug'

    if G.number_of_nodes() == 0:
        return None

    plt.figure(figsize=(15, 12))
    pos = nx.spring_layout(G, seed=42, k=0.6)
    gene_nodes = [n for n in G.nodes() if node_type.get(n) == 'gene']
    drug_nodes = [n for n in G.nodes() if node_type.get(n) == 'drug']

    nx.draw_networkx_edges(G, pos, alpha=0.35, width=0.8)
    nx.draw_networkx_nodes(G, pos, nodelist=gene_nodes, node_size=1000, alpha=0.9)
    nx.draw_networkx_nodes(G, pos, nodelist=drug_nodes, node_size=500, alpha=0.8)
    nx.draw_networkx_labels(G, pos, font_size=7)
    plt.title('Drug-gene network')
    plt.axis('off')
    out = FIGURES_DIR / '07_drug_gene_network.png'
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches='tight')
    plt.close()
    return out


def plot_heatmap(symbol_map):
    require_file(COUNTS_PATH, 'counts_matrix.csv')
    require_file(METADATA_PATH, 'metadata.csv')
    require_file(STEP4_SCORES_PATH, 'step4_scored_nodes.csv')

    counts_df = pd.read_csv(COUNTS_PATH)
    metadata_df = pd.read_csv(METADATA_PATH)
    scores_df = pd.read_csv(STEP4_SCORES_PATH)

    ref_samples = metadata_df.loc[metadata_df['group'] == REFERENCE_GROUP, 'sample'].tolist()
    case_samples = metadata_df.loc[metadata_df['group'] == CASE_GROUP, 'sample'].tolist()
    sample_order = ref_samples + case_samples

    top_genes = scores_df.sort_values('score', ascending=False)['gene_id'].astype(str).head(TOP_HEATMAP_GENES).tolist()
    needed_cols = ['gene_id'] + sample_order
    missing = [c for c in needed_cols if c not in counts_df.columns]
    if missing:
        raise ValueError(f'Faltan columnas en counts_matrix.csv: {missing}')

    matrix_df = counts_df[counts_df['gene_id'].astype(str).isin(top_genes)][needed_cols].copy()
    for col in sample_order:
        matrix_df[col] = pd.to_numeric(matrix_df[col], errors='coerce').fillna(0.0)

    matrix_df = matrix_df.set_index('gene_id').reindex(top_genes)
    matrix_df = np.log2(matrix_df + 1.0)
    z = matrix_df.sub(matrix_df.mean(axis=1), axis=0)
    std = matrix_df.std(axis=1).replace(0, 1)
    z = z.div(std, axis=0)

    row_labels = [symbol_map.get(g, g) for g in z.index]
    plt.figure(figsize=(12, 10))
    plt.imshow(z.values, aspect='auto')
    plt.yticks(range(len(row_labels)), row_labels, fontsize=8)
    plt.xticks(range(len(sample_order)), sample_order, rotation=90, fontsize=8)
    plt.colorbar(label='z-score of log2(count+1)')
    plt.title(f'Heatmap of top {TOP_HEATMAP_GENES} genes')
    plt.tight_layout()
    out = FIGURES_DIR / '08_heatmap_top_genes.png'
    plt.savefig(out, dpi=300, bbox_inches='tight')
    plt.close()
    return out


def export_for_cytoscape(symbol_map):
    outputs = []

    if STEP6_CORE_EDGES_PATH.exists():
        p = CYTOSCAPE_DIR / 'core_network_edges.csv'
        pd.read_csv(STEP6_CORE_EDGES_PATH).to_csv(p, index=False)
        outputs.append(p)

    if STEP6_CORE_NODES_PATH.exists():
        core_nodes = pd.read_csv(STEP6_CORE_NODES_PATH)
        scores_df = pd.read_csv(STEP4_SCORES_PATH) if STEP4_SCORES_PATH.exists() else pd.DataFrame()
        de_df = pd.read_csv(STEP3_DE_PATH) if STEP3_DE_PATH.exists() else pd.DataFrame()
        metrics_path = PROCESSED_DIR / 'step2_node_metrics.csv'
        metrics_df = pd.read_csv(metrics_path) if metrics_path.exists() else pd.DataFrame()

        merged = core_nodes.copy()
        merged['gene_symbol'] = merged['gene_id'].astype(str).map(symbol_map)
        for extra in [scores_df, de_df, metrics_df]:
            if not extra.empty and 'gene_id' in extra.columns:
                merged = merged.merge(extra, on='gene_id', how='left')

        p = CYTOSCAPE_DIR / 'core_network_nodes.csv'
        merged.to_csv(p, index=False)
        outputs.append(p)

    if STEP6_CORE_GRAPHML_PATH.exists():
        p = CYTOSCAPE_DIR / 'core_network.graphml'
        p.write_bytes(STEP6_CORE_GRAPHML_PATH.read_bytes())
        outputs.append(p)

    if STEP8_INTERACTIONS_PATH.exists():
        p = CYTOSCAPE_DIR / 'drug_gene_edges.csv'
        pd.read_csv(STEP8_INTERACTIONS_PATH).to_csv(p, index=False)
        outputs.append(p)

    return outputs


def export_for_neo4j(symbol_map):
    outputs = []

    if STEP4_SCORES_PATH.exists():
        scores_df = pd.read_csv(STEP4_SCORES_PATH)
        de_df = pd.read_csv(STEP3_DE_PATH) if STEP3_DE_PATH.exists() else pd.DataFrame()
        metrics_path = PROCESSED_DIR / 'step2_node_metrics.csv'
        metrics_df = pd.read_csv(metrics_path) if metrics_path.exists() else pd.DataFrame()

        genes_df = scores_df.copy()
        genes_df['gene_symbol'] = genes_df['gene_id'].astype(str).map(symbol_map)
        if not de_df.empty:
            cols = [c for c in ['gene_id', 'p_value', 'padj', 'neg_log10_padj'] if c in de_df.columns]
            genes_df = genes_df.merge(de_df[cols], on='gene_id', how='left')
        if not metrics_df.empty:
            cols = [c for c in ['gene_id', 'ND', 'BC'] if c in metrics_df.columns]
            genes_df = genes_df.merge(metrics_df[cols].drop_duplicates(subset=['gene_id']), on='gene_id', how='left')

        genes_df.insert(0, ':ID', genes_df['gene_id'].astype(str))
        genes_df[':LABEL'] = 'Gene'
        p = NEO4J_DIR / 'genes_nodes.csv'
        genes_df.to_csv(p, index=False)
        outputs.append(p)

    if STEP6_CORE_EDGES_PATH.exists():
        edges_df = pd.read_csv(STEP6_CORE_EDGES_PATH)
        rel_df = pd.DataFrame({
            ':START_ID': edges_df['gene1'].astype(str),
            ':END_ID': edges_df['gene2'].astype(str),
            'combined_score:float': pd.to_numeric(edges_df['combined_score'], errors='coerce'),
            ':TYPE': 'INTERACTS_WITH',
        })
        p = NEO4J_DIR / 'gene_interactions_relationships.csv'
        rel_df.to_csv(p, index=False)
        outputs.append(p)

    pathway_nodes = []
    gene_pathway_rels = []
    for file_name, source in [
        ('GO_Biological_Process_2023.csv', 'GO'),
        ('KEGG_2021_Human.csv', 'KEGG'),
        ('Reactome_2022.csv', 'Reactome'),
    ]:
        path = STEP7_DIR / file_name
        if not path.exists():
            continue
        df = pd.read_csv(path)
        if df.empty:
            continue
        std = _standardize_enrichment_table(df).sort_values('padj', ascending=True).head(TOP_ENRICHMENT_TERMS)
        for _, row in std.iterrows():
            term = str(row['term_clean'])
            term_id = f'{source}:{term}'
            pathway_nodes.append({':ID': term_id, 'name': term, 'source': source, ':LABEL': 'Pathway'})
            genes_text = next((row[c] for c in ['Genes', 'Lead_genes', 'Overlap'] if c in row.index), None)
            if isinstance(genes_text, str):
                if ';' in genes_text:
                    raw_genes = [g.strip().upper() for g in genes_text.split(';') if g.strip()]
                elif ',' in genes_text:
                    raw_genes = [g.strip().upper() for g in genes_text.split(',') if g.strip()]
                else:
                    raw_genes = []
                for gene_symbol in raw_genes:
                    gene_pathway_rels.append({':START_ID': gene_symbol, ':END_ID': term_id, ':TYPE': 'IN_PATHWAY'})

    if pathway_nodes:
        p = NEO4J_DIR / 'pathway_nodes.csv'
        pd.DataFrame(pathway_nodes).drop_duplicates(subset=[':ID']).to_csv(p, index=False)
        outputs.append(p)

    if gene_pathway_rels:
        p = NEO4J_DIR / 'gene_pathway_relationships.csv'
        pd.DataFrame(gene_pathway_rels).drop_duplicates().to_csv(p, index=False)
        outputs.append(p)

    if STEP8_INTERACTIONS_PATH.exists():
        interactions_df = pd.read_csv(STEP8_INTERACTIONS_PATH)
        if not interactions_df.empty:
            p1 = NEO4J_DIR / 'drug_nodes.csv'
            pd.DataFrame({':ID': interactions_df['drug_name'].dropna().astype(str).unique(), ':LABEL': 'Drug'}).to_csv(p1, index=False)
            outputs.append(p1)
            p2 = NEO4J_DIR / 'drug_gene_relationships.csv'
            pd.DataFrame({
                ':START_ID': interactions_df['drug_name'].astype(str),
                ':END_ID': interactions_df['gene_symbol'].astype(str),
                'interaction_score:float': pd.to_numeric(interactions_df['interaction_score'], errors='coerce'),
                'sources': interactions_df.get('sources', pd.Series([''] * len(interactions_df))).astype(str),
                ':TYPE': 'TARGETS',
            }).to_csv(p2, index=False)
            outputs.append(p2)

    return outputs


def write_report_guide():
    content = """# Gráficos y exportaciones para informe

## Figuras generadas
1. Volcano plot
2. PCA
3. Core network
4. GO Biological Process barplot y dotplot
5. KEGG barplot y dotplot
6. Reactome barplot y dotplot
7. Drug-gene network
8. Heatmap de top genes

## Cytoscape
Archivos en `data/processed/cytoscape/`:
- `core_network.graphml`
- `core_network_nodes.csv`
- `core_network_edges.csv`
- `drug_gene_edges.csv`

## Neo4j
Archivos en `data/processed/neo4j/`.

### Ejemplo de carga
```bash
neo4j-admin database import full neo4j \
  --nodes=data/processed/neo4j/genes_nodes.csv \
  --nodes=data/processed/neo4j/drug_nodes.csv \
  --nodes=data/processed/neo4j/pathway_nodes.csv \
  --relationships=data/processed/neo4j/gene_interactions_relationships.csv \
  --relationships=data/processed/neo4j/drug_gene_relationships.csv \
  --relationships=data/processed/neo4j/gene_pathway_relationships.csv
```
"""
    out = FIGURES_DIR / 'README_graficos_y_exportaciones.md'
    out.write_text(content, encoding='utf-8')
    return out


def main():
    ensure_dirs()
    symbol_map = load_gene_symbol_map()
    print('[1/8] Copying existing volcano and PCA...')
    copy_existing_figures()
    print('[2/8] Plotting core network...')
    print(f'Saved: {plot_core_network(symbol_map)}')
    print('[3/8] Plotting enrichment...')
    for path in plot_enrichment():
        print(f'Saved: {path}')
    print('[4/8] Plotting drug-gene network...')
    dg = plot_drug_gene_network()
    if dg:
        print(f'Saved: {dg}')
    print('[5/8] Plotting heatmap...')
    print(f'Saved: {plot_heatmap(symbol_map)}')
    print('[6/8] Exporting Cytoscape files...')
    for path in export_for_cytoscape(symbol_map):
        print(f'Saved: {path}')
    print('[7/8] Exporting Neo4j files...')
    for path in export_for_neo4j(symbol_map):
        print(f'Saved: {path}')
    print('[8/8] Writing report guide...')
    print(f'Saved: {write_report_guide()}')
    print('\nTodo listo.')
    print(f'Figuras: {FIGURES_DIR}')
    print(f'Cytoscape: {CYTOSCAPE_DIR}')
    print(f'Neo4j: {NEO4J_DIR}')


if __name__ == '__main__':
    main()
