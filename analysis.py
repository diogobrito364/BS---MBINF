import pandas as pd
from cobra.io import read_sbml_model
from cobra.flux_analysis import pfba, flux_variability_analysis, find_blocked_reactions


def load_sco_model(path="Sco-GEM.xml"):
    """Carrega o modelo Sco-GEM e identifica a reação objetivo."""
    model = read_sbml_model(path)
    biomass_id = list(model.objective.variables)[0].name
    return model, biomass_id


def model_overview(model):
    """Devolve o tamanho do modelo e o meio por defeito."""
    size = {
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
    }
    medium = pd.DataFrame.from_dict(
        model.medium, orient="index", columns=["max_uptake"]
    )
    return size, medium


def compare_fba_pfba(model, biomass_id):
    """
    Executa FBA e pFBA no wild type e compara a taxa de crescimento
    com a soma dos fluxos absolutos.
    """
    fba_sol = model.optimize()
    pfba_sol = pfba(model)

    results = pd.DataFrame([
        {
            "method": "FBA",
            "growth_rate": fba_sol.objective_value,
            "total_abs_flux": fba_sol.fluxes.abs().sum(),
        },
        {
            "method": "pFBA",
            "growth_rate": pfba_sol.fluxes[biomass_id],
            "total_abs_flux": pfba_sol.fluxes.abs().sum(),
        },
    ]).set_index("method")

    return results, fba_sol, pfba_sol

def target_in_wt(pfba_sol, biomass_id, target_id="DM_germicidinA_c",
                 substrate_id="EX_glc__D_e", n_carbons=6):
    """Devolve o fluxo do composto alvo, a biomassa, o substrato em C-mmol e o BPCY."""
    v_product = pfba_sol.fluxes[target_id]
    mu = pfba_sol.fluxes[biomass_id]
    substrate_uptake = abs(pfba_sol.fluxes[substrate_id])
    substrate_c = substrate_uptake * n_carbons
    bpcy = (v_product * mu) / substrate_c
    return v_product, mu, substrate_c, bpcy

from cobra.flux_analysis import flux_variability_analysis


def fva_robustness(
    model,
    target_id="DM_germicidinA_c",
    central_rxns=["PGI", "PFK", "PYK", "G6PDH2r", "CS", "ICL"],
):
    """
    Executa FVA a 100% e 90% do crescimento ótimo para:
    - reação alvo
    - todas as reações de troca (model.exchanges)
    - reações do metabolismo central do carbono
    E conta quantas reações do modelo não podem ter fluxo neste meio.
    """
    central_rxns = [r for r in central_rxns if r in model.reactions]

    exchange_ids = [r.id for r in model.exchanges]
    selected_ids = [target_id] + exchange_ids + central_rxns

    fva_100 = flux_variability_analysis(
        model, reaction_list=selected_ids, fraction_of_optimum=1.0
    )
    fva_90 = flux_variability_analysis(
        model, reaction_list=selected_ids, fraction_of_optimum=0.9
    )

    blocked = find_blocked_reactions(model)
    n_zero_flux = len(blocked)

    return fva_100, fva_90, n_zero_flux

def growth_at_glucose(model, glc_uptake):
    with model:
        model.reactions.EX_glc__D_e.lower_bound = -glc_uptake
        return model.slim_optimize(error_value=0)


def validate_chemostat(model, tsv_path="chemostat_glucose_limited.tsv"):
    data = pd.read_csv(tsv_path, sep="\t")

    rows = []
    for _, row in data.iterrows():
        glc = row["glucose_uptake_mmol_gDW_h"]
        mu_exp = row["growth_rate_h-1"]
        mu_pred = growth_at_glucose(model, glc)
        err = (mu_pred - mu_exp) / mu_exp * 100
        rows.append([glc, mu_exp, mu_pred, err])

    table = pd.DataFrame(rows, columns=["glucose_uptake", "measured", "predicted", "rel_error_%"])
    return table

def minimal_medium(model):
    wt_growth = model.slim_optimize(error_value=0)
    threshold = 0.01 * wt_growth
    medium = list(model.medium.keys())

    rows = []
    dispensable = []
    for rxn in medium:
        with model:
            model.reactions.get_by_id(rxn).lower_bound = 0
            mu = model.slim_optimize(error_value=0)
        if mu < threshold:
            rows.append([rxn, mu, "essencial"])
        else:
            rows.append([rxn, mu, "dispensável"])
            dispensable.append(rxn)

    single_table = pd.DataFrame(rows, columns=["exchange", "growth", "status"])

    pair_rows = []
    for i in range(len(dispensable)):
        for j in range(i + 1, len(dispensable)):
            r1 = dispensable[i]
            r2 = dispensable[j]
            with model:
                model.reactions.get_by_id(r1).lower_bound = 0
                model.reactions.get_by_id(r2).lower_bound = 0
                mu = model.slim_optimize(error_value=0)
            if mu < threshold:
                pair_rows.append([r1, r2, mu])

    pairs_table = pd.DataFrame(pair_rows, columns=["exchange_1", "exchange_2", "growth"])
    return single_table, pairs_table

def production_ceiling(model, target, biomass="BIOMASS_SCO_tRNA", min_growth_frac=0.10):
    wt_growth = model.slim_optimize(error_value=0)

    # (a) Crescimento não restringido
    with model:
        model.objective = target
        max_free = model.slim_optimize(error_value=0)

    # (b) Garantir pelo menos 10% da taxa de crescimento wild-type
    with model:
        model.reactions.get_by_id(biomass).lower_bound = min_growth_frac * wt_growth
        model.objective = target
        max_10 = model.slim_optimize(error_value=0)

    return wt_growth, max_free, max_10