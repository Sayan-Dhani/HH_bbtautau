#!/usr/bin/env python3
"""The b-tag shape SF normalisation: which eras apply it, the per-file sums, and the rescaling.

BtagShapeNormProducer (Analysis/histTupleDef.py) sums w0 and w0 * SF per cell for FLAF's
AnalysisCacheAggregator, and NormaliseBtagShapeSF rescales the stored SF with the aggregated
factors. A wrong key or an empty cell silently gives the factor 1, so the values are checked
here, not only that the chain runs.

Needs ROOT: run inside the analysis environment (source env.sh).
"""

import json
import os
import sys
import tempfile
import types
import unittest

import pytest

pytestmark = pytest.mark.needs_root

ana_repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for path in (ana_repo, os.path.dirname(ana_repo)):
    if path not in sys.path:
        sys.path.insert(0, path)
os.environ.setdefault("FLAF_PATH", os.path.join(ana_repo, "FLAF"))

import numpy as np
import ROOT

import Analysis.hh_bbtautau as analysis
import Analysis.histTupleDef as histTupleDef
from FLAF.Common.Utilities import DataFrameWrapper

ROOT.gROOT.SetBatch(True)

BINS = {
    "eTau_1": "channelId == 13 && nBJets == 1",
    "eTau_2": "channelId == 13 && nBJets >= 2",
}
CHANNEL_DEF = {"eTau": 13, "muTau": 23}

# channelId, nBJets, valid, weight_base, SF, lfUp_rel
EVENTS = [
    (13, 0, True, 1.0, 1.0, 1.0),  # no b-cand jet: SF exactly 1, in no cell
    (13, 1, True, 2.0, 0.5, 1.2),
    (13, 1, True, -1.0, 0.8, 1.1),
    (13, 2, True, 1.0, 1.5, 0.9),
    (13, 3, False, 7.0, 3.0, 1.0),  # not selected in this tree: w0 = 0
    (0, 2, True, 1.0, 2.0, 1.0),  # channelId 0 never reaches a histogram
]


def make_df(events=EVENTS):
    cols = list(zip(*events))
    data = {
        "channelId": np.array(cols[0], dtype=np.int32),
        "nBJets": np.array(cols[1], dtype=np.int32),
        "valid": np.array(cols[2], dtype=bool),
        "weight_base": np.array(cols[3], dtype=np.float32),
        "weight_bTagShape_Central": np.array(cols[4], dtype=np.float32),
        "weight_bTagShape_lfUp_rel": np.array(cols[5], dtype=np.float32),
    }
    return ROOT.RDF.FromNumpy(data)


def run_producer(events=EVENTS, bins=BINS):
    producer = histTupleDef.BtagShapeNormProducer({"bins": bins}, "BtagShapeNorm")
    setup = types.SimpleNamespace(
        global_params={
            "channelDefinition": CHANNEL_DEF,
            "channelSelection": list(CHANNEL_DEF),
        }
    )
    stub = types.SimpleNamespace(Initialize=lambda: None)
    dfw = producer.create_dfw(
        df=make_df(events), setup=setup, histTupleDef=stub, df_is_central=True
    )
    dfw = producer.prepare_dfw(dfw, "dataset")
    array = dfw.df.AsNumpy(producer.vars_to_save)
    return producer, producer.run(array)


class GetBtagShapeNormProducerTest(unittest.TestCase):
    def test_no_shape_sf(self):
        self.assertIsNone(analysis.GetBtagShapeNormProducer({"corrections": {}}))
        cfg = {"corrections": {"btag": {"modes": {"AnaTuple": "none"}}}}
        self.assertIsNone(analysis.GetBtagShapeNormProducer(cfg))

    def test_shape_sf(self):
        cfg = {
            "corrections": {
                "btag": {
                    "modes": {"AnaTuple": "shape"},
                    "normCacheProducer": "BtagShapeNorm",
                }
            }
        }
        self.assertEqual(analysis.GetBtagShapeNormProducer(cfg), "BtagShapeNorm")

    def test_shape_sf_without_producer(self):
        cfg = {"corrections": {"btag": {"modes": {"AnaTuple": "shape"}}}}
        with self.assertRaises(RuntimeError):
            analysis.GetBtagShapeNormProducer(cfg)


class BtagShapeNormProducerTest(unittest.TestCase):
    def test_sums(self):
        _, res = run_producer()
        self.assertAlmostEqual(res["weight_noSF_eTau_1"], 1.0)
        self.assertAlmostEqual(res["weight_noSF2_eTau_1"], 5.0)
        self.assertAlmostEqual(res["weight_withSF_Central_eTau_1"], 1.0 - 0.8)
        self.assertAlmostEqual(res["weight_withSF_lfUp_eTau_1"], 1.2 - 0.88, places=6)
        self.assertAlmostEqual(
            res["weight_withSF2_Central_eTau_1"], 1.0 + 0.64, places=6
        )
        # the event the tree does not select is not counted
        self.assertAlmostEqual(res["weight_noSF_eTau_2"], 1.0)
        self.assertAlmostEqual(res["weight_withSF_Central_eTau_2"], 1.5)

    def test_combine(self):
        producer, res = run_producer()
        total = producer.combine(final_dict=None, new_dict=res)
        total = producer.combine(final_dict=total, new_dict=res)
        for key, value in res.items():
            self.assertAlmostEqual(total[key], 2 * value)

    def test_overlapping_cells(self):
        bins = dict(BINS, eTau_all="channelId == 13")
        with self.assertRaisesRegex(RuntimeError, "more than one cell"):
            run_producer(bins=bins)

    def test_uncovered_event(self):
        bins = {"eTau_1": BINS["eTau_1"]}  # nBJets >= 2 of a selected channel left out
        with self.assertRaisesRegex(RuntimeError, "no cell"):
            run_producer(bins=bins)


class CheckDynamicCapAppliedTest(unittest.TestCase):
    def check(self, cfg, factors):
        with tempfile.TemporaryDirectory() as tmp:
            norm_file = os.path.join(tmp, "aggregatedCache.json")
            with open(norm_file, "w") as f:
                json.dump(factors, f)
            histTupleDef.CheckDynamicCapApplied("BtagShapeNorm", cfg, norm_file)

    def test_cap_configured_and_applied(self):
        self.check(
            {"dynamic_cap": {"guard": [0.5, 2]}}, {"Central": {}, "_dynamic_cap": {}}
        )

    def test_cap_configured_not_applied(self):
        with self.assertRaisesRegex(RuntimeError, "aggregated without it"):
            self.check({"dynamic_cap": {"guard": [0.5, 2]}}, {"Central": {}})

    def test_no_cap(self):
        self.check({}, {"Central": {}})


class NormaliseBtagShapeSFTest(unittest.TestCase):
    def test_rescaling(self):
        factors = {
            "norm_Central_eTau_1": 2.0,
            "norm_Central_eTau_2": 0.5,
            "norm_lfUp_eTau_1": 4.0,
            "norm_lfUp_eTau_2": 1.0,
        }
        with tempfile.TemporaryDirectory() as tmp:
            norm_file = os.path.join(tmp, "aggregatedCache.json")
            with open(norm_file, "w") as f:
                json.dump({"Central": factors}, f)
            corrections = types.SimpleNamespace(
                aggregated_caches={"BtagShapeNorm": norm_file},
                global_params={"payload_producers": {"BtagShapeNorm": {"bins": BINS}}},
            )
            dfw = DataFrameWrapper(make_df())
            histTupleDef.NormaliseBtagShapeSF(
                dfw,
                producer="BtagShapeNorm",
                corrections=corrections,
                uncName="Central",
                uncScale="Central",
                is_central=True,
            )
            out = dfw.df.AsNumpy(
                ["weight_bTagShape_Central", "weight_bTagShape_lfUp_rel"]
            )
        sf = np.array([e[4] for e in EVENTS])
        rel = np.array([e[5] for e in EVENTS])
        f_c = np.array([1.0, 2.0, 2.0, 0.5, 0.5, 1.0])  # no cell: factor 1
        f_lf = np.array([1.0, 4.0, 4.0, 1.0, 1.0, 1.0])
        np.testing.assert_allclose(out["weight_bTagShape_Central"], sf * f_c, rtol=1e-6)
        np.testing.assert_allclose(
            out["weight_bTagShape_lfUp_rel"], rel * f_lf / f_c, rtol=1e-6
        )


if __name__ == "__main__":
    unittest.main()
