import pandas as pd
from sklearn.manifold import TSNE
import matplotlib.pyplot as plt
import seaborn as sns
from adjustText import adjust_text

if __name__=="__main__":
    mashtree_dist_matrix = pd.read_csv('../mashtree/dist_mtx.tsv', sep='\t')
    phage_names = mashtree_dist_matrix.pop('phage_name')

    # t-SNE
    tsne = TSNE(n_components=2, max_iter=10000, n_iter_without_progress=10, verbose=3,
                perplexity=30, random_state=42, n_jobs=7)
    tsne_results = tsne.fit_transform(mashtree_dist_matrix)
    df_tsne = pd.DataFrame(data=tsne_results, columns=['Component 1', 'Component 2'])
    df_tsne['category'] = ['prophage' if phage_name.startswith('ETP') else 'phage' for phage_name in phage_names]

    # Plotting
    plt.figure(figsize=(8, 8), dpi=300)
    ax = plt.gca()
    # Plot phages
    sns.scatterplot(
        data=df_tsne[df_tsne['category'] == 'phage'],
        x='Component 1',
        y='Component 2',
        color='gray',
        label='Refseq Phages',
        s=30,
        alpha=0.5,
        ax=ax
    )
    # Plot prophages
    prophage_data = df_tsne[df_tsne['category'] == 'prophage']
    scatter = sns.scatterplot(
        data=prophage_data,
        x='Component 1',
        y='Component 2',
        color='red',
        label='Prophages',
        s=60,
        alpha=0.7,
        ax=ax
    )
    texts = []

    for i, row in prophage_data.iterrows():
        x, y = row['Component 1'], row['Component 2']
        name = phage_names[i]

        label_x = x
        label_y = y

        texts.append(ax.annotate(
            name,
            xy=(x, y),
            xytext=(label_x, label_y),
            fontsize=9,
            bbox=dict(
                boxstyle='round,pad=0.3',
                fc='white',
                ec='red',
                alpha=0.9,
                zorder=3  # Highest layer
            ),
            ha='center',
            va='center'
        ))
    adjust_text(texts=texts, force_text=0.7, force_static=2)

    plt.title('t-SNE Prophage vs Refseq Phage Similarity')
    plt.xlabel('Component 1')
    plt.ylabel('Component 2')
    plt.legend(loc='upper right')
    plt.tight_layout()
    plt.savefig('../mashtree/tsne.png')
    plt.clf()