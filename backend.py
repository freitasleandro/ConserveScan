from Bio import AlignIO
import numpy as np
import pandas as pd
import io

def calcular_conservacao(fasta_content: str, window_size: int, conservation_threshold: float):
    """
    Calcula a conservação em janelas deslizantes a partir de um alinhamento FASTA.

    Parâmetros:
        fasta_content (str): Conteúdo do arquivo FASTA (sequências alinhadas)
        window_size (int): Tamanho da janela deslizante
        conservation_threshold (float): Limite mínimo de conservação (%)

    Retorna:
        df (pd.DataFrame): Tabela com conservação média por janela
        conserved_regions (pd.DataFrame): Regiões acima do limite
        info (dict): Informações gerais do alinhamento
    """
    alignment = AlignIO.read(io.StringIO(fasta_content), "fasta")
    n_seq = len(alignment)
    aln_len = alignment.get_alignment_length()

    seqs = [str(rec.seq).upper() for rec in alignment]
    array = np.array([list(s) for s in seqs])

    # Conservação por posição
    conservation = []
    for i in range(aln_len):
        col = array[:, i]
        valid = col[col != "-"]
        if len(valid) == 0:
            conservation.append(0)
        else:
            counts = np.unique(valid, return_counts=True)[1]
            conservation.append(100 * counts.max() / len(valid))
    conservation = np.array(conservation)

    # Janela deslizante
    window_scores = []
    positions = []
    for i in range(0, aln_len - window_size + 1):
        mean_cons = np.mean(conservation[i:i + window_size])
        window_scores.append(mean_cons)
        positions.append(i + 1)

    df = pd.DataFrame({
        "Posição_inicial": positions,
        "Posição_final": [p + window_size - 1 for p in positions],
        "Conservação_média_%": np.round(window_scores, 2)
    })

    conserved_regions = df[df["Conservação_média_%"] >= conservation_threshold]

    info = {
        "n_seq": n_seq,
        "aln_len": aln_len
    }

    return df, conserved_regions, info

