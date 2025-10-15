import streamlit as st
import matplotlib.pyplot as plt
import pandas as pd
import io
from backend import calcular_conservacao

st.set_page_config(page_title="Analisador de Conservação", layout="wide")
st.title("🧬 Analisador de Conservação em Alinhamentos FASTA - Grupo GeneBio - UFBA")

st.write("""
Este aplicativo foi desenvolvido para identificar automaticamente regiões conservadas em alinhamentos múltiplos de sequências biológicas.
Basta carregar um arquivo FASTA contendo o alinhamento, definir o tamanho da janela deslizante e o limite mínimo de conservação (percentual de posições idênticas) para obter uma análise detalhada da conservação ao longo das posições alinhadas.

O sistema calcula, em cada trecho da sequência, o grau médio de identidade entre as posições e destaca as regiões que atendem aos critérios definidos pelo usuário.

Desenvolvido por:
Prof. Leandro Martins de Freitas - leandromartins<at>ufba.br - Grupo Genética e Bioinformática – Instituto Multidisciplinar em Saúde – Universidade Federal da Bahia (UFBA)

Objetivo:
Oferecer uma ferramenta prática e interativa para a análise de conservação em alinhamentos múltiplos, permitindo uma avaliação rápida e reprodutível com base em parâmetros personalizados.
""")

uploaded_file = st.file_uploader("📂 Envie o arquivo FASTA", type=["fasta", "fa", "aln"])

if uploaded_file is not None:
    fasta_content = uploaded_file.getvalue().decode("utf-8")

    window_size = st.number_input("Tamanho da janela deslizante", min_value=1, value=10)
    threshold = st.slider("Limite mínimo de conservação (%)", 0, 100, 80, step=5)

    with st.spinner("Analisando o alinhamento..."):
        try:
            df, conserved_regions, info = calcular_conservacao(fasta_content, window_size, threshold)
            st.success(f"✅ Alinhamento com {info['n_seq']} sequências e {info['aln_len']} posições.")

            st.subheader("🔍 Regiões conservadas")
            if conserved_regions.empty:
                st.info("Nenhuma região com conservação acima do limite definido.")
            else:
                st.dataframe(conserved_regions, use_container_width=True)

            # Gráfico
            fig, ax = plt.subplots(figsize=(12, 4))
            ax.plot(df["Posição_inicial"], df["Conservação_média_%"], label="Conservação média (%)")
            ax.axhline(threshold, color="red", linestyle="--", label=f"Limite {threshold}%")
            ax.set_xlabel("Posição inicial da janela")
            ax.set_ylabel("Conservação (%)")
            ax.set_title("Perfil de conservação ao longo do alinhamento")
            ax.legend()
            st.pyplot(fig)

            # Download
            csv = df.to_csv(index=False).encode("utf-8")
            st.download_button("⬇️ Baixar tabela completa (CSV)", csv, "conservacao.csv", "text/csv")

        except Exception as e:
            st.error(f"Erro durante a análise: {e}")
else:
    st.info("Carregue um arquivo FASTA para iniciar a análise.")

