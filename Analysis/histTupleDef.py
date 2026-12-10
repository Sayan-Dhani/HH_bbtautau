import importlib
import numpy as np
from FLAF.Common.Utilities import *
from FLAF.Common.HistHelper import *
from Corrections.CorrectionsCore import getSystName, central
from Analysis.GetCrossWeights import *

initialized = False
analysis = None


def Initialize():
    global initialized
    if not initialized:
        headers_dir = os.path.dirname(os.path.abspath(__file__))
        ROOT.gROOT.ProcessLine(f".include {os.environ['ANALYSIS_PATH']}")
        ROOT.gInterpreter.Declare(f'#include "FLAF/include/HistHelper.h"')
        ROOT.gInterpreter.Declare(f'#include "FLAF/include/Utilities.h"')
        ROOT.gROOT.ProcessLine(f'#include "FLAF/include/MT2.h"')
        ROOT.gROOT.ProcessLine(f'#include "FLAF/include/Lester_mt2_bisect.cpp"')
        ROOT.gROOT.ProcessLine('#include "FLAF/include/AnalysisTools.h"')
        ROOT.gROOT.ProcessLine('#include "FLAF/include/AnalysisMath.h"')
        ROOT.gInterpreter.Declare(f'#include "include/LHEVariables.h"')
        initialized = True


def analysis_setup(setup):
    global analysis
    analysis_import = setup.global_params["analysis_import"]
    analysis = importlib.import_module(f"{analysis_import}")


def GetDfw(df, setup, dataset_name, *, corrections):
    global_params = setup.global_params
    era = global_params["era"]
    kwargset = {}

    kwargset["isData"] = global_params["process_group"] == "data"
    kwargset["isSignal"] = global_params["process_group"] == "signals"
    kwargset["wantTriggerSFErrors"] = global_params.get("compute_rel_weights", False)
    kwargset["wantScales"] = global_params["compute_unc_variations"]
    kwargset["colToSave"] = []
    kwargset["deepTauVersion"] = global_params["deepTauVersion"]
    kwargset["bTagWPString"] = "Medium"
    kwargset["pNetWPstring"] = "Loose"
    kwargset["region"] = global_params["region"]
    kwargset["isCentral"] = True
    datasetType = 3
    if global_params["process_name"] == "TT":
        datasetType = 1
    if global_params["process_name"] == "DY":
        datasetType = 2
    kwargset["whichType"] = datasetType
    dfw = analysis.DataFrameBuilderForHistograms(df, global_params, era, **kwargset)
    dfw.corrections = corrections
    dfw.df = corrections.applyBosonicRecoil(dfw.df)
    new_dfw = analysis.PrepareDfForHistograms(dfw)
    return new_dfw


central_df_weights_computed = False
btag_shape_normalisers = {}


def NormaliseBtagShapeSF(dfw, *, producer, corrections, uncName, uncScale, is_central):
    """Rescale the stored b-tag shape SF so that it keeps the dataset's MC yield.

    weight_bTagShape_Central becomes SF * norm_Central[bin] and each
    weight_bTagShape_<syst>_rel becomes (SF_syst * norm_syst) / (SF * norm_Central), with
    the factors of the dataset's aggregated cache (BtagShapeNormProducer below). The
    renormalisation is Corrections' own btagShapeWeightCorrector, the one its
    `shape_and_norm` mode uses.
    """
    from Corrections.btag import btagShapeWeightCorrector

    norm_file = corrections.aggregated_caches.get(producer)
    if norm_file is None:
        raise RuntimeError(
            f"The aggregated cache of {producer} was not provided, so the b-tag shape SF"
            " cannot be normalised. HistTupleProducerTask passes it when"
            " corrections.btag.normCacheProducer names the producer; a standalone"
            " HistTupleProducer.py needs --aggregatedCacheFiles"
            f" {producer}:<path to aggregatedCache.json>."
        )
    # Keyed by the file too: the factors are per dataset, and a process may handle several.
    key = (producer, norm_file)
    if key not in btag_shape_normalisers:
        bins = corrections.global_params["payload_producers"][producer]["bins"]
        btag_shape_normalisers[key] = btagShapeWeightCorrector(
            norm_file_path=norm_file, bins=bins
        )
    # The SF variations are only used by the norm uncertainties of the nominal tree.
    rel_branches = []
    if is_central:
        rel_branches = sorted(
            str(c)
            for c in dfw.df.GetColumnNames()
            if str(c).startswith("weight_bTagShape_") and str(c).endswith("_rel")
        )
    dfw.df = btag_shape_normalisers[key].UpdateBtagWeight(
        df=dfw.df, unc_src=uncName, unc_scale=uncScale, sf_branches=rel_branches
    )


def DefineWeightForHistograms(
    *,
    dfw,
    isData,
    uncName,
    uncScale,
    unc_cfg_dict,
    hist_cfg_dict,
    global_params,
    final_weight_name,
    df_is_central,
    corrections,
):
    global central_df_weights_computed
    is_central = uncName == central
    btag_norm_producer = analysis.GetBtagShapeNormProducer(global_params)
    if not isData and (not central_df_weights_computed or not df_is_central):
        lepton_legs = ["tau1", "tau2"]
        offline_legs = ["tau1", "tau2", "b1", "b2"]
        triggers_to_use = set()
        channels = global_params["channelSelection"]
        for channel in channels:
            trigger_list = global_params.get("triggers", {}).get(channel, [])
            for trigger in trigger_list:
                if trigger not in corrections.trigger_dict.keys():
                    raise RuntimeError(
                        f"Trigger does not exist in triggers.yaml, {trigger}"
                    )
                triggers_to_use.add(trigger)
        dfw.df, all_weights = corrections.getNormalisationCorrections(
            dfw.df,
            lepton_legs=lepton_legs,
            offline_legs=offline_legs,
            trigger_names=triggers_to_use,
            unc_source=uncName,
            unc_scale=uncScale,
            ana_caches=None,
            return_variations=is_central and global_params["compute_unc_histograms"],
            use_genWeight_sign_only=True,
        )
        if "trigger" in global_params.get("corrections", {}):
            defineTriggersCentralWeights(dfw)
            defineTriggersWeightsErrors(dfw)
        if btag_norm_producer is not None:
            NormaliseBtagShapeSF(
                dfw,
                producer=btag_norm_producer,
                corrections=corrections,
                uncName=uncName,
                uncScale=uncScale,
                is_central=df_is_central,
            )
        if df_is_central:
            central_df_weights_computed = True

    categories = global_params["categories"]
    boosted_categories = global_params.get("boosted_categories", [])
    process_group = global_params["process_group"]

    # isDY = process_group == "DY"
    weights_this_process = set(corrections.to_apply.keys())

    total_weight_expression = (
        # channel, cat, boosted_categories --> these are not needed in the GetWeight function therefore I just put some placeholders
        analysis.GetWeight(
            global_params["channels_to_consider"],
            weights_this_process=weights_this_process,
            weight_base_name=global_params.get("weight_base_branch", "weight_base"),
            apply_btag_shape=btag_norm_producer is not None,
        )
        if process_group != "data"
        else "1"
    )  # are we sure?

    weight_name = "final_weight"
    if weight_name not in dfw.df.GetColumnNames():
        dfw.df = dfw.df.Define(weight_name, total_weight_expression)

    if not is_central and type(unc_cfg_dict) == dict:
        if (
            uncName in unc_cfg_dict.keys()
            and "expression" in unc_cfg_dict[uncName].keys()
        ):
            weight_name = unc_cfg_dict[uncName]["expression"].format(scale=uncScale)
    dfw.df = dfw.df.Define(final_weight_name, weight_name)


SF_CENTRAL = "weight_bTagShape_Central"
SF_PREFIX = "weight_bTagShape_"
REL_SUFFIX = "_rel"


class BtagShapeNormProducer:

    def __init__(self, cfg, payload_name, *args):
        self.cfg = cfg
        self.payload_name = payload_name
        self.bins = cfg["bins"]
        self.weight_column = "weight_base"
        self.is_central = True
        self.systs = []

    def create_dfw(
        self,
        *,
        df,
        setup,
        histTupleDef,
        df_is_central,
        **kwargs,
    ):
        # Initialize declares the analysis headers, so the bin expressions may use their
        # helpers. It is called on the `histTupleDef` argument, not on this file's globals:
        # FLAF loads histTupleDef by path, while this class is imported as
        # Analysis.histTupleDef, a second copy of the module with its own `initialized`.
        # Nothing else of the histogram-stage setup (GetDfw, the weights) is needed: the
        # bins and w0 read only anaTuple columns.
        histTupleDef.Initialize()
        self.weight_column = setup.global_params.get(
            "weight_base_branch", "weight_base"
        )
        self.is_central = df_is_central
        return DataFrameWrapper(df)

    def prepare_dfw(self, dfw, dataset):
        cols = {str(c) for c in dfw.df.GetColumnNames()}
        # A shifted tree stores only what the shift changes (as <name>__delta, which
        # CreateDataFrame turns back into <name>); weight_base, channelId and the like stay in
        # the nominal tree, a friend named Central. GetColumnNames lists those only as
        # Central.<name>, but expressions resolve the bare name through the friend.
        for col in [SF_CENTRAL, self.weight_column, "channelId", "nBJets"]:
            if col not in cols and f"{central}.{col}" not in cols:
                raise RuntimeError(
                    f"{col} is not in the anaTuple, so the b-tag shape normalisation cannot"
                    " be derived. The `btag` correction must run in `shape` mode at the"
                    " AnaTuple stage."
                )

        # The AnalysisCache stage reads the trees without dropping the events a shifted tree
        # does not select (filter_valid=False), while HistTuple drops them. They get w0 = 0
        # here instead of being filtered, so that a file never ends up with no rows.
        valid = "valid" if "valid" in cols else "true"
        dfw.df = dfw.df.Define(
            "btagNorm_w0",
            f"return {valid} ? static_cast<double>({self.weight_column}) : 0.;",
        )
        self.vars_to_save = ["btagNorm_w0"]

        # The SF applied in this tree is always named weight_bTagShape_Central: in a JES tree
        # it holds the JES-varied SF. The variations of the SF itself only enter the nominal
        # tree, where HistTuple renormalises them too.
        self.systs = ["Central"]
        dfw.df = dfw.df.Define(
            "btagNorm_w_Central", f"return btagNorm_w0 * {SF_CENTRAL};"
        )
        rel_cols = sorted(
            c for c in cols if c.startswith(SF_PREFIX) and c.endswith(REL_SUFFIX)
        )
        if self.is_central:
            for rel_col in rel_cols:
                syst = rel_col[len(SF_PREFIX) : -len(REL_SUFFIX)]
                # AnalysisCacheAggregator reads the syst name up to the first "_".
                if "_" in syst:
                    raise RuntimeError(f"Unexpected b-tag shape SF branch {rel_col}.")
                self.systs.append(syst)
                dfw.df = dfw.df.Define(
                    f"btagNorm_w_{syst}",
                    f"return btagNorm_w0 * {SF_CENTRAL} * {rel_col};",
                )
        self.vars_to_save.extend(f"btagNorm_w_{syst}" for syst in self.systs)

        for bin_name, bin_def in self.bins.items():
            dfw.df = dfw.df.Define(f"btagNorm_bin_{bin_name}", f"return {bin_def};")
            self.vars_to_save.append(f"btagNorm_bin_{bin_name}")
        return dfw

    def run(self, array, keep_all_columns=False):
        res = {}
        w0 = np.asarray(array["btagNorm_w0"])
        for bin_name in self.bins:
            mask = np.asarray(array[f"btagNorm_bin_{bin_name}"], dtype=bool)
            res[f"weight_noSF_{bin_name}"] = float(np.sum(w0[mask]))
            for syst in self.systs:
                w = np.asarray(array[f"btagNorm_w_{syst}"])
                res[f"weight_withSF_{syst}_{bin_name}"] = float(np.sum(w[mask]))
        return res

    def combine(self, *, final_dict, new_dict):
        if final_dict is None:
            return dict(new_dict)
        for key, value in new_dict.items():
            final_dict[key] += value
        return final_dict
