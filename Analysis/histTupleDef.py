import importlib
import json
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
# One btagShapeWeightCorrector per (producer, aggregated cache file). It is kept at module level
# on purpose: the corrector owns the ROOT appliers its Redefines call, so it must outlive the
# event loop of every tree that uses it. Corrections.btag_norm cannot be used instead: btag
# runs only at AnaTuple, so it is not in corrections.to_apply at HistTuple.
btag_shape_normalisers = {}


def CheckDynamicCapApplied(producer, producer_cfg, norm_file):
    """Raise if `dynamic_cap` is configured but the aggregated cache was made without it.

    FLAF's aggregator records the caps it chose under the top-level key `_dynamic_cap`. An
    aggregator that predates the cap (cms-flaf/FLAF#408) ignores the setting and writes plain
    per-cell factors, which in sparse cells flip sign or explode, so such a cache is refused
    rather than silently used.
    """
    if not producer_cfg.get("dynamic_cap"):
        return
    with open(norm_file) as f:
        factors = json.load(f)
    if "_dynamic_cap" not in factors:
        raise RuntimeError(
            f"payload_producers.{producer}.dynamic_cap is set, but {norm_file} was"
            " aggregated without it (no `_dynamic_cap` record). It needs a FLAF with"
            " Analysis/BtagShapeNorm.py (cms-flaf/FLAF#408); produce the aggregated cache"
            " again with it."
        )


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
        producer_cfg = corrections.global_params["payload_producers"][producer]
        CheckDynamicCapApplied(producer, producer_cfg, norm_file)
        bins = producer_cfg["bins"]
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
    """AnalysisCache producer: per-dataset normalisation of the stored b-tag shape SF.

    The AnaTuple stage stores the per-event b-tag shape SF as weight_bTagShape_Central (plus
    weight_bTagShape_<syst>_rel). On its own the SF changes the MC yield, which BTV's shape
    calibration must not do, so the yield is restored per dataset and per cell of
    `payload_producers.<name>.bins` with f = sum(w0) / sum(w0 * SF), w0 = weight_base.

    FLAF's BtagShapeProducer derives the same factor from the centralJet_* vectors, which
    anaTuples up to v2608 do not store; this producer reads the stored SF instead. Its per-file
    sums use the keys of FLAF's BtagShapeProducer (weight_noSF[2]_<bin>,
    weight_withSF[2]_<syst>_<bin>), so FLAF's AnalysisCacheAggregator turns them into
    norm_<syst>_<bin>, and NormaliseBtagShapeSF applies them with Corrections'
    btagShapeWeightCorrector. The squared sums are what FLAF's `dynamic_cap` needs for its
    N_eff check; the aggregator of the current FLAF pin ignores them.
    """

    def __init__(self, cfg, payload_name, *args):
        self.cfg = cfg
        self.payload_name = payload_name
        self.bins = cfg["bins"]
        self.weight_column = "weight_base"
        self.is_central = True
        self.systs = []
        self.channel_ids = []

    def create_dfw(
        self,
        *,
        df,
        setup,
        histTupleDef,
        df_is_central,
        **kwargs,
    ):
        # AnalysisCacheProducer has already called Initialize; calling it on the
        # `histTupleDef` argument (FLAF's copy of the module, loaded by path) is a no-op kept
        # so that the producer also works when driven on its own.
        histTupleDef.Initialize()
        global_params = setup.global_params
        self.weight_column = global_params.get("weight_base_branch", "weight_base")
        # The channels whose events must all be normalised (see run).
        channel_def = global_params["channelDefinition"]
        channels = global_params.get(
            "channels_to_consider", global_params["channelSelection"]
        )
        self.channel_ids = [int(channel_def[ch]) for ch in channels]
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
        # here instead of being filtered, so that a file never ends up with fewer rows than
        # its input.
        valid = "valid" if "valid" in cols else "true"
        dfw.df = dfw.df.Define(
            "btagNorm_w0",
            f"return {valid} ? static_cast<double>({self.weight_column}) : 0.;",
        )
        ids = " || ".join(f"channelId == {i}" for i in self.channel_ids) or "false"
        dfw.df = dfw.df.Define("btagNorm_selected", f"return {ids};")
        self.vars_to_save = ["btagNorm_w0", "btagNorm_selected"]

        # The SF applied in this tree is always named weight_bTagShape_Central. In a JES or
        # JER tree it is the nominal BTV SF evaluated on the shifted jets (not BTV's
        # up_jes/down_jes SF). The variations of the SF itself only enter the nominal tree,
        # where HistTuple renormalises them too.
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
        w0 = np.asarray(array["btagNorm_w0"], dtype=float)
        weights = {
            syst: np.asarray(array[f"btagNorm_w_{syst}"], dtype=float)
            for syst in self.systs
        }
        n_bins = np.zeros(len(w0), dtype=int)
        for bin_name in self.bins:
            mask = np.asarray(array[f"btagNorm_bin_{bin_name}"], dtype=bool)
            n_bins += mask
            res[f"weight_noSF_{bin_name}"] = float(np.sum(w0[mask]))
            res[f"weight_noSF2_{bin_name}"] = float(np.sum(w0[mask] ** 2))
            for syst, w in weights.items():
                res[f"weight_withSF_{syst}_{bin_name}"] = float(np.sum(w[mask]))
                res[f"weight_withSF2_{syst}_{bin_name}"] = float(np.sum(w[mask] ** 2))
        self.check_bins(w0, weights, n_bins, np.asarray(array["btagNorm_selected"]))
        return res

    def check_bins(self, w0, weights, n_bins, selected):
        """The cells must not overlap, and must cover every event whose SF is not 1.

        btagShapeWeightCorrector takes the first cell an event matches, and gives the
        factor 1 to an event in no cell, so an overlap would count an event in two sums,
        and an event of a selected channel left out of every cell would keep its SF
        unnormalised. Events of other channels (e.g. channelId 0) never reach a histogram.

        The coverage is checked in the nominal tree only. A JES/JER tree stores the SF as a
        delta to the nominal one with an 8-bit mantissa (FLAF DeltaImpl<float>), so an event
        that loses its last b-candidate jet under the shift has an SF of 1 only to about 1e-3
        there, though it is exactly 1. The cells are the same in every tree.
        """
        counted = w0 != 0
        overlap = counted & (n_bins > 1)
        if np.any(overlap):
            raise RuntimeError(
                f"{self.payload_name}: {int(np.sum(overlap))} events fall into more than"
                f" one cell of payload_producers.{self.payload_name}.bins; the cells must"
                " be disjoint."
            )
        if not self.is_central:
            return
        outside = counted & (n_bins == 0) & selected.astype(bool)
        for syst, w in weights.items():
            not_one = outside & ~np.isclose(w, w0, rtol=1e-6, atol=0.0)
            if np.any(not_one):
                raise RuntimeError(
                    f"{self.payload_name}: {int(np.sum(not_one))} events of the selected"
                    f" channels have a b-tag shape SF ({syst}) different from 1 but fall"
                    f" into no cell of payload_producers.{self.payload_name}.bins, so their"
                    " SF would stay unnormalised. Extend the cells to cover them."
                )

    def combine(self, *, final_dict, new_dict):
        if final_dict is None:
            return dict(new_dict)
        for key, value in new_dict.items():
            final_dict[key] += value
        return final_dict
