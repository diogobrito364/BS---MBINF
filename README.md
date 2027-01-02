# Biologia de Sistemas 2026/27 — Grupo 4 · Germicidin A

Trabalho de grupo (MSc Bioinformatics, UMinho) sobre *Streptomyces coelicolor* A3(2) com o modelo **Sco-GEM v1.3.1**.
Composto-alvo do grupo: **Germicidin A** — reação `DM_germicidinA_c` · biomassa `BIOMASS_SCO_tRNA`.

## Estrutura do repositório

| Ficheiro / pasta | Conteúdo | Responsável |
|---|---|---|
| `GermicidinA.ipynb` | Notebook das alíneas 1.1–1.6 | Diogo Brito |
| `analysis.py` | Módulo com as funções das alíneas 1.x | Diogo Brito |
| `analysis_parte2.py` | Módulo das alíneas **2.2** (M1152) e **2.4** (MEWpy) | David Manuel Silva Fernandes |
| `parte_2_2_e_2_4.ipynb` | Notebook das alíneas 2.2 e 2.4 (só importa `analysis_parte2`) | David Manuel Silva Fernandes |
| `resultados/` | CSV/JSON do EA da 2.4 (evitam repetir corridas longas) | David Manuel Silva Fernandes |
| Ficheiros por definir | Alíneas 1.6–2.1 | Ana Monteiro |
| Ficheiros por definir | Alíneas 3.1–3.2 (por confirmar) | Joana (apelido por confirmar) |
| `Sco-GEM.xml` | Modelo fornecido pela UC | — |
| `chemostat_glucose_limited.tsv`, `Proteomics_data.tsv` | Dados fornecidos pela UC | — |
| `SystemBiology_BS.pdf` | Guião do trabalho | — |

A entrega final da UC é **um módulo + um notebook**. Até lá, cada parte vive no seu ficheiro (sem conflitos no Git); quem fizer a junção segue a secção "Juntar os módulos".

## Ambiente (o da professora)

Python 3.12 · COBRApy 0.32.1 · MEWpy 1.1.0 · solver **glpk** (`model.solver = 'glpk'`).

```bash
conda create -n sysbio python=3.12 -y && conda activate sysbio
pip install "numpy==2.5.3" "scipy==1.18.1" "pandas==2.3.3" "optlang==1.9.1" "swiglpk==5.0.13" \
            "cobra==0.32.1" "reframed==1.6.0" "inspyred==1.0.3" "jmetalpy==1.10.0" "mewpy==1.1.0" \
            "matplotlib==3.11.2" notebook
```

Versões conferidas com o `environment.yml` da professora (ficheiro do `Metabolismo.zip`): as dez versões fixadas acima coincidem. O `environment.yml` também instala `sympy==1.14.0`, `ray==2.60.1` (só para `mp=True`; aqui usa-se `mp=False`), `ipywidgets` e `gurobipy` (opcional: o trabalho usa glpk). Em alternativa, usar diretamente `conda env create -f environment.yml`.

## Como correr

1. Clonar o repositório e abrir o notebook a partir da **raiz** (`Sco-GEM.xml` tem de estar aí).
2. `parte_2_2_e_2_4.ipynb` → *Kernel → Restart & Run All* (≈ 1 min): a 2.2 é calculada e a 2.4 lê os CSV de `resultados/`.
3. Para repetir o EA da 2.4, mudar os parâmetros na célula "Parâmetros do EA". O nome do CSV inclui seed, população, gerações, tamanho máximo e nº de genes excluídos,
   por isso parâmetros novos correm o EA de novo sem misturar resultados. Tempos medidos (1 CPU): GKO ≈ 0,3 s e GOU padrão ≈ 1,1 s por avaliação.

| | Versão entregue | Execução final sugerida (≈ 10–15 min cada) |
|---|---|---|
| GKO (população × gerações) | 40 × 14 = 560 avaliações | 50 × 40 = 2000 |
| GOU (população × gerações) | 12 × 12 = 144 avaliações | 30 × 20 = 600 |

A seed é fixa (`1`) e o EA do MEWpy é reprodutível com a mesma seed, versões e parâmetros.

## Dados: atenção ao nome de `Proteomics_data.tsv`

O guião refere `data/proteomics_data.tsv` (p minúsculo, pasta `data/`), mas no repositório o ficheiro está na raiz como `Proteomics_data.tsv` (P maiúsculo).
No Windows e no macOS qualquer grafia funciona; no Linux (e noutras máquinas que corram o notebook) `Proteomics_data.tsv` ≠ `proteomics_data.tsv` e dá `FileNotFoundError`.
Escolher **uma** grafia, renomear o ficheiro com `git mv` (em dois passos se o sistema não distinguir maiúsculas) e usar a mesma no código das alíneas 3.x. Decisão por definir, a tomar por outro elemento do grupo.

## IDs das reações: atenção a `DM_RED_c`

O ID da reação da undecilprodigiosina (Grupo 2) é **`DM_RED_c`**, com `c` minúsculo, tanto no `Sco-GEM.xml` como na tabela do guião (`SystemBiology_BS.pdf`). Escrito com maiúscula (`DM_RED_C`) não existe no modelo e dá `KeyError`; já foi escrito assim por engano em notas de trabalho. Copiar o ID do modelo ou de `TARGETS_7` em `analysis_parte2.py`.

## Divisão do trabalho

| Pessoa | Alíneas |
|---|---|
| Diogo Brito | 1.1 – 1.6 |
| Ana Monteiro | 1.6 – 2.1 (alinhar a sobreposição da 1.6 com o Diogo) |
| David Manuel Silva Fernandes | 2.2 e 2.4 |
| Joana (apelido por confirmar) | 3.1 e 3.2 (por confirmar) |

## Juntar os módulos (no fim)

1. Correr o teste de nomes repetidos (deve imprimir uma lista vazia; se não, renomear do lado de `analysis_parte2.py`):

   ```bash
   python - <<'PY'
   import ast
   def nomes(path):
       tree = ast.parse(open(path, encoding="utf-8").read())
       out = {n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
       out |= {t.id for n in tree.body if isinstance(n, ast.Assign) for t in n.targets if isinstance(t, ast.Name)}
       return out
   print(sorted(nomes("analysis.py") & nomes("analysis_parte2.py")))
   PY
   ```
2. Colar o conteúdo de `analysis_parte2.py` (sem o docstring inicial) no fim de `analysis.py` e trocar `import analysis_parte2 as p2` por `import analysis as p2` nas células copiadas.
3. Colar as células de `parte_2_2_e_2_4.ipynb` no fim de `GermicidinA.ipynb` e apagar os ficheiros duplicados.

## Declaração de uso de IA

As recomendações da UMinho (abril 2026) e os slides da UC pedem que se declare o uso de IA: ferramenta, tipo de ajuda e fase. A regra desta UC (proibido, condicionado ou livre) e o formato exigido estão por confirmar com a docente.

| Quem | Ferramenta | Tipo de ajuda | Fase | Verificado por |
|---|---|---|---|---|
| David Manuel Silva Fernandes | Claude (Anthropic) | Escrita e revisão do código e dos textos das alíneas 2.2 e 2.4; README e `.gitignore`; verificação numérica numa sandbox | Desenvolvimento e revisão final (dezembro 2026 – janeiro 2027) | David Manuel Silva Fernandes (a confirmar antes da entrega) |
| Diogo Brito | por declarar | por declarar | por declarar | por declarar |
| Ana Monteiro | por declarar | por declarar | por declarar | por declarar |
| Joana (apelido por confirmar) | por declarar | por declarar | por declarar | por declarar |

Cada pessoa continua responsável por verificar as saídas e as referências das alíneas que assina.
