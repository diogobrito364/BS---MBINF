"""
analysis_parte2.py — Parte 2 do trabalho de Biologia de Sistemas (MSc Bioinformatics, 2026/27)
Grupo 4 · Germicidin A (reação-alvo ``DM_germicidinA_c``) · alíneas 2.2 e 2.4

Modelo ........ Sco-GEM v1.3.1 (``Sco-GEM.xml``), biomassa ``BIOMASS_SCO_tRNA``
Ambiente ...... Python 3.12 · COBRApy 0.32.1 · MEWpy 1.1.0 · solver glpk (o da professora)

Este módulo só chama funções do COBRApy e do MEWpy, tal como nos materiais da UC.
Não há algoritmos escritos de raiz: o que não vem da professora são pequenos
utilitários (ler tabelas, aplicar limites, guardar CSV).

Proveniência (função -> notebook/célula da professora)
------------------------------------------------------
load_model ............. solution_SO [04]  (model.solver = 'glpk'); leitura SBML do COBRApy
cluster_genes .......... guião 2.2 (tabela act/red/cpk/cda); seleção por intervalo de IDs
ceilings_a_b ........... solution_FBA [33]-[34] (objetivo dentro de ``with model:`` + slim_optimize);
                         guião 1.6 (a) e (b)
m1152_comparison ....... solution_FBA [42]-[45] e FBA_student_guided [57]
                         (``with model:`` + ``gene.knock_out()``); ME_StrainDesign p. 31
gene_reactions ......... atributos do COBRApy (gene.reactions, reaction.gene_reaction_rule)
essential_gene_ids ..... solution_SO [06] (find_essential_genes); ME_StrainDesign p. 19-20
build_problem .......... solution_SO [09], [11], [20] (GKOProblem/GOUProblem + BPCY + CandidateSize);
                         ME_StrainDesign p. 11, 21, 24 (WYIELD, ``non_target``)
run_design ............. solution_SO [11], [14], [20] (EA(problem, max_generations, mp=False),
                         ea.run(simplify=True)); ``population_size`` e ``seed`` são kwargs
                         documentados do EA do MEWpy 1.1.0; ME_StrainDesign p. 22 ("define sempre uma seed")
designs_table .......... solution_SO [17], [23] (get_representation / get_fitness / get_constraints);
                         ME_StrainDesign p. 22 (tabela ordenada por BPCY e Size)
audit_solution ......... solution_SO [18], [24] (aplicar a solução em ``with model:`` + pfba);
                         solution_FBA [29] (FVA); ME_StrainDesign p. 31 (FVA no ótimo do mutante)
gou_reference_check .... ME_StrainDesign p. 24-25 (``problem.solution_to_constraints``)
flux_floor_scan ........ solution_FBA [33]-[34] (``with model:`` + limites); sem EA
environment_record ..... ME_StrainDesign p. 38 (checklist de reprodutibilidade)
run_design_cached ...... utilitário do grupo (CSV em ``resultados/``); não vem da professora

Nota de integração com analysis.py
----------------------------------
Este módulo é autónomo: não importa o ``analysis.py`` (alíneas 1.1-1.6). Na junção final:
  * se o ``analysis.py`` já definir ``load_model``, as constantes (BIOMASS_ID, GLC_EX, ...) ou uma função
    equivalente a ``ceilings_a_b`` (tetos da 1.6), usar essas definições e apagar a versão repetida daqui;
  * antes de juntar os ficheiros, correr o teste de nomes repetidos do README (secção "Juntar os módulos").
"""
import json
import logging
import platform
import re
import time
import warnings
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import numpy as np
import pandas as pd
import cobra
from cobra.io import read_sbml_model
from cobra.flux_analysis import pfba, flux_variability_analysis
from cobra.flux_analysis.variability import find_essential_genes
from mewpy.problems import GKOProblem, GOUProblem
from mewpy.optimization import EA, BPCY, WYIELD, CandidateSize

warnings.filterwarnings("ignore", category=FutureWarning)  # como em solution_SO [02]

# --------------------------------------------------------------------------------------
# Constantes do trabalho
# --------------------------------------------------------------------------------------
MODEL_FILE = "Sco-GEM.xml"            # na raiz do repositório
BIOMASS_ID = "BIOMASS_SCO_tRNA"
GLC_EX = "EX_glc__D_e"
TARGET_ID = "DM_germicidinA_c"        # Grupo 4 — Germicidin A
GCS_GENE = "SCO7221"                  # gcs, germicidina sintase (PKS tipo III)

#: os 7 compostos-alvo do guião (grupo -> composto); IDs exatos do Sco-GEM
TARGETS_7 = {
    "EX_act_e": (1, "Actinorhodin"),
    "DM_RED_c": (2, "Undecylprodigiosin"),      # atenção: 'c' minúsculo
    "EX_CDA_e": (3, "CDA"),
    "DM_germicidinA_c": (4, "Germicidin A"),
    "DM_geosmin_c": (5, "Geosmin"),
    "DM_msh_c": (6, "Mycothiol"),
    "DM_albflon_c": (7, "Albaflavenone"),
}

#: clusters apagados em M1152 (intervalos SCO inclusivos; guião 2.2)
CLUSTERS = {
    "act": (5071, 5092),
    "red": (5877, 5898),
    "cpk": (6273, 6288),
    "cda": (3210, 3249),
}

CEILING_B_FRACTION = 0.10   # guião 1.6 (b): μ >= 10 % do crescimento do wild type
NUMERIC_NOISE = 1e-9        # SO_exercise [01]: valores como 3,5e-31 são ruído numérico (= 0)
RESULTS_DIR = "resultados"

# parâmetros documentados do WYIELD no MEWpy 1.1.0 (só usados na auditoria manual)
WYIELD_ALPHA = 0.3
WYIELD_OBJ_FRAC = 0.99


# --------------------------------------------------------------------------------------
# Leitura do modelo
# --------------------------------------------------------------------------------------
def _find_file(name: str) -> Path:
    """Procura um ficheiro na pasta de trabalho e na pasta do módulo."""
    for base in (Path.cwd(), Path(__file__).resolve().parent):
        candidate = base / name
        if candidate.exists():
            return candidate
    raise FileNotFoundError(
        f"'{name}' não encontrado em {Path.cwd()} nem em {Path(__file__).resolve().parent}. "
        "Pôr o ficheiro na raiz do repositório (ver README)."
    )


def load_model(path: str = MODEL_FILE):
    """Lê o Sco-GEM, fixa o solver glpk (solution_SO [04]) e o objetivo = biomassa."""
    model = read_sbml_model(str(_find_file(path)))
    model.solver = "glpk"
    model.objective = BIOMASS_ID
    return model


def carbon_atoms(model, exchange_id: str = GLC_EX) -> int:
    """Número de átomos de carbono do metabolito de uma reação de troca (glucose = 6)."""
    met = next(iter(model.reactions.get_by_id(exchange_id).metabolites))
    return int(met.elements["C"])


# --------------------------------------------------------------------------------------
# 2.2 — super-hospedeiro M1152
# --------------------------------------------------------------------------------------
def cluster_genes(model, clusters: dict = CLUSTERS) -> dict:
    """IDs dos genes do modelo dentro de cada intervalo SCO (guião 2.2). Devolve {cluster: [ids]}."""
    found = {name: [] for name in clusters}
    for gene in model.genes:
        match = re.fullmatch(r"SCO(\d+)", gene.id)
        if not match:
            continue
        number = int(match.group(1))
        for name, (low, high) in clusters.items():
            if low <= number <= high:
                found[name].append(gene.id)
    return {name: sorted(ids) for name, ids in found.items()}


def ceilings_a_b(model, target: str, mu_wt: float, fraction: float = CEILING_B_FRACTION):
    """Tetos de produção do guião 1.6: (a) sem exigência de crescimento; (b) com μ >= 10 % de μ_wt.

    Cada cálculo fica dentro de ``with model:``, por isso o modelo nunca fica alterado.
    """
    with model:
        model.objective = target
        ceiling_a = model.slim_optimize(error_value=float("nan"))
    with model:
        model.reactions.get_by_id(BIOMASS_ID).lower_bound = fraction * mu_wt
        model.objective = target
        ceiling_b = model.slim_optimize(error_value=float("nan"))
    return ceiling_a, ceiling_b


@dataclass
class M1152Result:
    genes_by_cluster: dict
    genes: list
    reactions: list          # reações desativadas pela deleção (GPR deixa de ser funcional)
    mu_wt: float
    mu_m1152: float
    table: pd.DataFrame      # 7 alvos, tetos (a) e (b) antes/depois

    @property
    def n_genes(self) -> int:
        return len(self.genes)

    @property
    def n_reactions(self) -> int:
        return len(self.reactions)

    @property
    def delta_mu_pct(self) -> float:
        return 100.0 * (self.mu_m1152 - self.mu_wt) / self.mu_wt


def _clean(value: float, noise: float = NUMERIC_NOISE) -> float:
    """Ruído numérico (incluindo -0.0) passa a 0.0, como pede SO_exercise [01]."""
    return 0.0 if abs(value) < noise else float(value)


def _delta_pct(before: float, after: float) -> float:
    return 100.0 * (after - before) / before if before and before > 0 else float("nan")


def m1152_comparison(model, targets: dict = TARGETS_7, clusters: dict = CLUSTERS) -> M1152Result:
    """Alínea 2.2: apaga os genes dos 4 clusters de M1152 e compara os 7 alvos antes e depois."""
    genes_by_cluster = cluster_genes(model, clusters)
    genes = sorted({g for ids in genes_by_cluster.values() for g in ids})

    mu_wt = model.slim_optimize()
    before = {t: ceilings_a_b(model, t, mu_wt) for t in targets}

    with model:                                           # padrão solution_FBA [42]-[45]
        for gene_id in genes:
            model.genes.get_by_id(gene_id).knock_out()
        reactions = sorted(r.id for r in model.reactions if not r.functional)
        mu_m1152 = model.slim_optimize()
        after = {t: ceilings_a_b(model, t, mu_wt) for t in targets}   # 10 % do μ do wild type

    rows = []
    for rid, (group, name) in targets.items():
        (a0, b0), (a1, b1) = before[rid], after[rid]
        rows.append({
            "Grupo": group, "Composto": name, "Reação": rid,
            "Teto (a) antes": a0, "Teto (a) depois": a1, "Δ (a) %": _delta_pct(a0, a1),
            "Teto (b) antes": b0, "Teto (b) depois": b1, "Δ (b) %": _delta_pct(b0, b1),
        })
    return M1152Result(genes_by_cluster, genes, reactions, mu_wt, mu_m1152, pd.DataFrame(rows))


def gene_reactions(model, gene_id: str, disabled=None) -> pd.DataFrame:
    """Reações catalisadas por um gene (e, opcionalmente, se foram desativadas em M1152)."""
    rows = []
    for rxn in sorted(model.genes.get_by_id(gene_id).reactions, key=lambda r: r.id):
        row = {"Reação": rxn.id, "GPR": rxn.gene_reaction_rule, "Equação": rxn.build_reaction_string()}
        if disabled is not None:
            row["Desativada em M1152?"] = rxn.id in set(disabled)
        rows.append(row)
    return pd.DataFrame(rows)


def producer_genes(model, target: str = TARGET_ID) -> list:
    """Genes das reações que produzem diretamente o metabolito do alvo."""
    metabolite = next(iter(model.reactions.get_by_id(target).metabolites))
    genes = set()
    for rxn in metabolite.reactions:
        if rxn.id != target and rxn.get_coefficient(metabolite) > 0:
            genes |= {g.id for g in rxn.genes}
    return sorted(genes)


# --------------------------------------------------------------------------------------
# 2.4 — desenho de estirpes com MEWpy
# --------------------------------------------------------------------------------------
def essential_gene_ids(model) -> list:
    """Genes essenciais (limiar por defeito do COBRApy = 1 % do ótimo; solution_SO [06], slides p. 19)."""
    return sorted(g.id for g in find_essential_genes(model, processes=1))   # processes=1: slides p. 20


def build_problem(model, kind: str, target: str = TARGET_ID, max_size: int = 4, non_target=None):
    """GKOProblem ou GOUProblem **padrão** com BPCY + WYIELD + CandidateSize (ME_StrainDesign p. 21, 24).

    O BPCY do MEWpy divide pelo fluxo de captação em mmol. Com a glucose como único
    carbono (6 C) basta dividir o resultado por 6 para obter C-mmol (ver ``designs_table``);
    o ranking não muda.
    """
    if kind not in ("GKO", "GOU"):
        raise ValueError("kind tem de ser 'GKO' ou 'GOU'")
    evaluators = [
        BPCY(BIOMASS_ID, target, uptake=GLC_EX),
        WYIELD(BIOMASS_ID, target),
        CandidateSize(maximize=False),
    ]
    problem_class = GKOProblem if kind == "GKO" else GOUProblem
    options = {"candidate_max_size": max_size}
    if non_target:
        options["non_target"] = list(non_target)      # genes essenciais fora do espaço de procura (p. 21)
    return problem_class(model, fevaluation=evaluators, **options)


def run_design(model, kind: str, generations: int, population: int, seed: int,
               max_size: int = 4, target: str = TARGET_ID, non_target=None):
    """Corre o EA como em solution_SO [11]/[20], com seed e tamanho de população explícitos."""
    logging.getLogger("jmetal").setLevel(logging.WARNING)       # menos ruído nos notebooks
    problem = build_problem(model, kind, target, max_size, non_target)
    ea = EA(problem, max_generations=generations, mp=False, population_size=population, seed=seed)
    start = time.time()
    final_population = ea.run(simplify=True)
    meta = {
        "kind": kind, "target": target, "generations": generations, "population": population,
        "seed": seed, "max_size": max_size, "evaluations": generations * population,
        "seconds": round(time.time() - start, 1), "algorithm": ea.algorithm_name,
        "n_non_target": len(non_target) if non_target else 0, "n_solutions": len(final_population),
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    return problem, final_population, meta


def designs_table(final_population, n_c: int, noise: float = NUMERIC_NOISE) -> pd.DataFrame:
    """Tabela das soluções do EA, ordenada por BPCY (C-mmol), WYIELD e tamanho."""
    rows = []
    for solution in final_population:
        bpcy, wyield, size = solution.get_fitness()
        bpcy = 0.0 if abs(bpcy) < noise else float(bpcy)
        rows.append({
            "Modification": {g: float(v) for g, v in solution.get_representation().items()},
            "Size": int(size),
            "BPCY (MEWpy)": bpcy,
            "BPCY (C-mmol)": bpcy / n_c,
            "WYIELD": float(wyield),
            "constraints": {r: (tuple(float(x) for x in b) if isinstance(b, (tuple, list)) else float(b))
                            for r, b in solution.get_constraints().items()},
        })
    return _sort_designs(pd.DataFrame(rows))


def _sort_designs(table: pd.DataFrame) -> pd.DataFrame:
    """BPCY (C-mmol) e WYIELD decrescentes, depois tamanho crescente.

    O WYIELD é arredondado a 6 casas só para ordenar, para que diferenças de 1e-12
    não impeçam o desempate pelo tamanho.
    """
    keys = table.assign(_bpcy=table["BPCY (C-mmol)"].round(9), _wyield=table["WYIELD"].round(6))
    order = keys.sort_values(["_bpcy", "_wyield", "Size"], ascending=[False, False, True]).index
    return table.loc[order].reset_index(drop=True)


def save_designs(table: pd.DataFrame, meta: dict, path) -> None:
    """Guarda a tabela em CSV (dicionários em JSON) e os metadados num .json ao lado."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    out = table.copy()
    out["Modification"] = out["Modification"].map(json.dumps)
    out["constraints"] = out["constraints"].map(lambda d: json.dumps({k: v for k, v in d.items()}))
    out.to_csv(path, index=False)
    path.with_suffix(".json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")


def load_designs(path):
    """Lê o CSV de ``save_designs`` e devolve (tabela, metadados)."""
    path = Path(path)
    table = pd.read_csv(path)
    table["Modification"] = table["Modification"].map(json.loads)
    table["constraints"] = table["constraints"].map(
        lambda s: {k: (tuple(v) if isinstance(v, list) else v) for k, v in json.loads(s).items()})
    meta = json.loads(path.with_suffix(".json").read_text(encoding="utf-8"))
    return _sort_designs(table), meta


def run_design_cached(model, kind: str, generations: int, population: int, seed: int,
                      max_size: int = 4, target: str = TARGET_ID, non_target=None,
                      results_dir: str = RESULTS_DIR, force: bool = False):
    """Corre o EA ou, se já existir um resultado com os mesmos parâmetros, lê-o de ``resultados/``.

    O nome do ficheiro inclui kind, alvo, gerações, população, seed, tamanho máximo e nº de genes excluídos.
    Para repetir a corrida: ``force=True`` ou apagar o CSV.
    """
    tag = f"_nt{len(non_target)}" if non_target else ""
    path = Path(results_dir) / f"2_4_{kind}_{target}_g{generations}_p{population}_s{seed}_k{max_size}{tag}.csv"
    if path.exists() and not force:
        table, meta = load_designs(path)
        meta["origem"] = f"lido de {path}"
        return table, meta
    _, final_population, meta = run_design(model, kind, generations, population, seed,
                                           max_size, target, non_target)
    table = designs_table(final_population, carbon_atoms(model))
    save_designs(table, meta, path)
    meta["origem"] = f"calculado e guardado em {path}"
    return table, meta


def _apply_constraints(model, constraints: dict) -> None:
    """Aplica as restrições do MEWpy como limites de reações (solution_SO [24]); escalar -> (b, b)."""
    for reaction_id, bounds in constraints.items():
        reaction = model.reactions.get_by_id(reaction_id)
        reaction.bounds = (bounds, bounds) if np.isscalar(bounds) else tuple(bounds)


def audit_solution(model, constraints: dict | None = None, target: str = TARGET_ID,
                   n_c: int | None = None) -> dict:
    """Auditoria à mão de um desenho (guião 2.4): aplica as modificações em ``with model:`` e mede.

    Devolve μ, fluxo pFBA do produto, FVA mín./máx. do produto no ótimo do mutante,
    BPCY em C-mmol e o WYIELD recalculado com a fórmula documentada do MEWpy
    (α = 0,3; FVA a 99 %). O WYIELD manual serve só para conferir o do MEWpy.
    """
    n_c = n_c or carbon_atoms(model)
    constraints = constraints or {}
    empty = {"viável": False, "μ (h⁻¹)": float("nan"), "v alvo (pFBA)": float("nan"),
             "FVA mín.": float("nan"), "FVA máx.": float("nan"), "BPCY (C-mmol)": float("nan"),
             "WYIELD (fórmula)": float("nan"), "substrato (C-mmol)": float("nan")}
    with model:
        _apply_constraints(model, constraints)
        mu = model.slim_optimize(error_value=float("nan"))
        if not mu > 1e-9:
            return empty
        solution = pfba(model)
        fva_100 = flux_variability_analysis(model, [target], fraction_of_optimum=1.0, processes=1)
        fva_99 = flux_variability_analysis(model, [target], fraction_of_optimum=WYIELD_OBJ_FRAC, processes=1)
    v_pfba = _clean(solution.fluxes[target])
    substrate = float(-solution.fluxes[GLC_EX]) * n_c
    return {
        "viável": True,
        "μ (h⁻¹)": float(mu),
        "v alvo (pFBA)": v_pfba,
        "FVA mín.": _clean(fva_100.loc[target, "minimum"]),
        "FVA máx.": _clean(fva_100.loc[target, "maximum"]),
        "BPCY (C-mmol)": _clean(v_pfba * float(mu) / substrate) if substrate > 0 else float("nan"),
        "WYIELD (fórmula)": WYIELD_ALPHA * float(fva_99.loc[target, "maximum"])
                            + (1 - WYIELD_ALPHA) * float(fva_99.loc[target, "minimum"]),
        "substrato (C-mmol)": substrate,
    }


def design_summary(model, designs: dict, target: str = TARGET_ID) -> pd.DataFrame:
    """Tabela final de desenhos (ME_StrainDesign p. 34): uma linha por desenho.

    ``designs`` = {nome: (modificações, restrições)}; o wild type é a primeira linha.
    """
    n_c = carbon_atoms(model)
    wild_type = audit_solution(model, {}, target, n_c)
    rows = []
    for name, (modification, constraints) in {"Wild type": ({}, {}), **designs}.items():
        audit = wild_type if name == "Wild type" else audit_solution(model, constraints, target, n_c)
        rows.append({"Desenho": name, "Modificações": modification or "nenhuma",
                     "Tamanho": len(modification), **audit,
                     "μ / μ_wt": audit["μ (h⁻¹)"] / wild_type["μ (h⁻¹)"]})
    return pd.DataFrame(rows)


def gou_reference_check(problem, target: str = TARGET_ID, genes=None, levels=(2, 8, 32, 0)) -> pd.DataFrame:
    """Mostra o que o GOUProblem faz com a referência pFBA por defeito (ME_StrainDesign p. 24-25).

    Os níveis multiplicam o fluxo de referência. Se o fluxo de referência do alvo é 0,
    sobre-expressar os genes da via não gera nenhuma restrição.
    """
    reference_flux = problem.reference.get(target, 0.0)
    rows = []
    for gene in genes or []:
        for level in levels:
            constraints = problem.solution_to_constraints({gene: level})
            rows.append({"Gene": gene, "Nível": level, "Fluxo de referência do alvo": reference_flux,
                         "N.º de restrições": len(constraints), "Restrições": constraints})
    return pd.DataFrame(rows)


def flux_floor_scan(model, target: str = TARGET_ID, fractions=None) -> pd.DataFrame:
    """Exploração ilustrativa (não é um resultado de desenho): impor um piso de fluxo ao alvo.

    Sobre-expressar a via com uma referência não nula equivale a impor um limite inferior ao
    fluxo do alvo. Aqui fá-lo-se diretamente (``with model:`` + limites), como piso = fração do
    teto (b) de 1.6, e mede-se o custo em crescimento. Sem EA, sem sementes.
    """
    fractions = np.linspace(0, 0.9, 10) if fractions is None else fractions
    n_c = carbon_atoms(model)
    mu_wt = model.slim_optimize()
    _, ceiling_b = ceilings_a_b(model, target, mu_wt)
    upper = model.reactions.get_by_id(target).upper_bound
    rows = []
    for fraction in fractions:
        floor = float(fraction * ceiling_b)
        audit = audit_solution(model, {target: (floor, upper)}, target, n_c)
        rows.append({"Piso (fração do teto b)": float(fraction), "Piso do alvo": floor,
                     "μ / μ_wt": audit["μ (h⁻¹)"] / mu_wt, **audit})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------
# Reprodutibilidade (ME_StrainDesign p. 38)
# --------------------------------------------------------------------------------------
def _version(package: str) -> str:
    try:
        return metadata.version(package)
    except metadata.PackageNotFoundError:
        return "não instalado"


def environment_record(model, settings: dict | None = None) -> dict:
    """Versões, modelo, meio e parâmetros do EA, para registar no notebook."""
    try:
        import swiglpk
        glpk_version = swiglpk.glp_version()
    except Exception:                                    # pragma: no cover
        glpk_version = "n/d"
    record = {
        "Python": platform.python_version(),
        "COBRApy": cobra.__version__,
        "MEWpy": _version("mewpy"),
        "optlang": _version("optlang"),
        "GLPK": glpk_version,
        "Solver do modelo": model.solver.interface.__name__.split(".")[-1],
        "Modelo": f"{model.id}: {len(model.reactions)} reações, {len(model.metabolites)} metabolitos, "
                  f"{len(model.genes)} genes",
        "Objetivo": BIOMASS_ID,
        "Meio (componentes)": len(model.medium),
        "Captação de glucose (limite)": model.medium.get(GLC_EX),
        "Alvo do grupo": TARGET_ID,
    }
    if settings:
        record.update(settings)
    return record
