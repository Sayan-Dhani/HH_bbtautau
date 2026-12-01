"""cclub (UZH) Run-3 VBF classifier v7 for 2022/23 as an AnalysisCache payload.

Model: gitlab.cern.ch/cclubbtautau/AnalysisCore, branch cclub_cmssw15010,
data/DNN_models/HHRun3DNN/vbf_model_v7_22-23 (5 ONNX folds, fold = event % 5, each file a
5-network mean; softmax over HH, TT, DY). The neutrino regression it needs is
neutrino_regression_model_v0_22-23 (one TF SavedModel, applied to every event).

The inputs follow cclub's inference code (src/VBFONNXRuntimeInterface.cc, src/HHRun3DNNInterface.cc,
python/HHDNN.py, src/HHUtils.cc GetJets) with one deliberate change: cclub's VBF jet pair (chosen
by the VBFjTag network) is replaced by VBF-Net (the `VBFNet` payload, a dependency):
  - VBF slots 1/2 (px, py, pz, E): the VBF-Net quarks q1/q2 (`point` head), ordered by their
    regressed pT (cclub orders the jets by pT; VBF-Net's q1 is the larger-eta quark),
  - VBFjj_mass and etaprod_vbfjvbfj: the VBF-Net high-level heads mjj and eta_prod,
  - VBFdeltaR: Delta R of the two quark four-vectors,
  - PNet QvG of the VBF slots: the two leading-pT clean VBF jets (VBFJet_isClean),
  - Fox-Wolfram moments: the quarks in place of the VBF jets; the extra central jets are the
    clean jets with |eta| < 2.5 except the two leading-pT ones.
The weights are cclub's (trained on reco VBF jets), so the scores are an implementation check,
not a tuned discriminant. Events outside eTau/muTau/tauTau, without VBF-Net acceptance or
without any H->bb candidate (resolved or boosted) get `default_value`, and so do events outside
the models' input domain: a hadronic tau with a decay mode other than 0, 1, 10, 11 (the
neutrino regression cannot embed it) or a non-finite MET covariance (NaN in some NanoAOD
events; it makes the regression, then the scores, NaN). Any score that still comes out
non-finite is written as `default_value` too.
"""

import os

import awkward as ak
import numpy as np

# FLAF channelId -> cclub pairType (0 muTau, 1 eTau, 2 tauTau)
PAIR_TYPE = {23: 0, 13: 1, 33: 2}
LEPTON_CHANNELS = (13, 23)  # tau1 is an electron or a muon
TAU_DECAY_MODES = (
    0,
    1,
    10,
    11,
)  # hadronic-tau decay modes in both models' vocabularies
MET_COV = ["met_covXX", "met_covXY", "met_covYY"]
DM_LEPTON_VBF = (
    -999
)  # VBF DNN categorical vocabulary for an e/mu leg: {-999, 0, 1, 10, 11}
DM_LEPTON_NU = -1  # neutrino regression convention (HHRun3DNNInterface::SetEventInputs)
NO_BJET_TAG = (
    -999.0
)  # VBF DNN: b-jet tagger scores without a b-jet pair (cclub GetJets default)
NO_BJET_TAG_NU = -1.0  # neutrino regression: same, masked to -1 in SetEventInputs
NO_QVG = -999.0  # cclub default of vbfjet{1,2}_btagQvG
CENTRAL_ABS_ETA = 2.5  # cclub max_bjet_eta with extEtaAcc: extra central jets
N_FOLDS = 5
OUTPUT_COLUMNS = ["HH", "TT", "DY"]  # model output order

SCALAR_INPUTS = [
    "event",
    "channelId",
    "Hbb_isValid",
    "boosted_baseline",
    "met_pt",
    "met_phi",
    "met_covXX",
    "met_covXY",
    "met_covYY",
    "SelectedFatJet_pt_boosted",
    "SelectedFatJet_eta_boosted",
    "SelectedFatJet_phi_boosted",
    "SelectedFatJet_mass_boosted",
]
for _leg in (1, 2):
    SCALAR_INPUTS += [
        f"tau{_leg}_{v}" for v in ["pt", "eta", "phi", "mass", "decayMode", "charge"]
    ]
    SCALAR_INPUTS += [
        f"b{_leg}_{v}"
        for v in [
            "pt",
            "eta",
            "phi",
            "mass",
            "btagPNetB",
            "btagPNetCvB",
            "btagPNetCvL",
            "HHbtag",
        ]
    ]
CLEAN_JET_VARS = ["pt", "eta", "phi", "mass", "btagPNetQvG"]
CLEAN_JET_PREFIX = "VBFDNN_cleanJet_"
VBFNET_P4 = [f"q{i}_{c}" for i in (1, 2) for c in ["E", "px", "py", "pz"]]
VBFNET_KEYS = VBFNET_P4 + ["mjj", "eta_prod"]


# ---------------------------------------------------------------- kinematics helpers
def p4_from_ptetaphim(pt, eta, phi, mass):
    """(px, py, pz, E) as ROOT::Math::PtEtaPhiMVector, E = sqrt(p^2 + m^2)."""
    pt, eta, phi, mass = (np.asarray(x, np.float64) for x in (pt, eta, phi, mass))
    px = pt * np.cos(phi)
    py = pt * np.sin(phi)
    pz = pt * np.sinh(eta)
    e = np.sqrt(px**2 + py**2 + pz**2 + mass**2)
    return px, py, pz, e


def rotate(px, py, phi_ref):
    """Rotate the transverse momentum by -phi_ref (cclub RotateToPhi, i.e. phi - phi_lep)."""
    c, s = np.cos(phi_ref), np.sin(phi_ref)
    return px * c + py * s, py * c - px * s


def delta_phi(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


class Vec:
    """Columnar four-vector (px, py, pz, E), float64 numpy arrays."""

    def __init__(self, px, py, pz, e):
        self.px, self.py, self.pz, self.e = (
            np.asarray(x, np.float64) for x in (px, py, pz, e)
        )

    @classmethod
    def from_ptetaphim(cls, pt, eta, phi, mass):
        return cls(*p4_from_ptetaphim(pt, eta, phi, mass))

    def __add__(self, other):
        return Vec(
            self.px + other.px, self.py + other.py, self.pz + other.pz, self.e + other.e
        )

    def rotated(self, phi_ref):
        px, py = rotate(self.px, self.py, phi_ref)
        return Vec(px, py, self.pz, self.e)

    def masked(self, keep, value=0.0):
        return Vec(*(np.where(keep, x, value) for x in self.pxpypze()))

    @property
    def pt(self):
        return np.hypot(self.px, self.py)

    @property
    def eta(self):
        return np.arcsinh(self.pz / self.pt)

    @property
    def phi(self):
        return np.arctan2(self.py, self.px)

    @property
    def mass(self):
        """TLorentzVector::M(): -sqrt(-m^2) for space-like vectors."""
        m2 = self.e**2 - self.px**2 - self.py**2 - self.pz**2
        return np.sign(m2) * np.sqrt(np.abs(m2))

    def pxpypze(self):
        return [self.px, self.py, self.pz, self.e]

    def epxpypz(self):
        return [self.e, self.px, self.py, self.pz]


def select_by_pt(v1, v2):
    """(leading, subleading) in pT, per event."""
    first = v1.pt >= v2.pt
    lead = Vec(*(np.where(first, a, b) for a, b in zip(v1.pxpypze(), v2.pxpypze())))
    sub = Vec(*(np.where(first, b, a) for a, b in zip(v1.pxpypze(), v2.pxpypze())))
    return lead, sub


def fixed_to_jagged(per_object, counts):
    """Per-event objects given as a list of equal-length arrays (one per object slot); keep the
    first `counts[i]` slots of event i."""
    stacked = np.stack(per_object, axis=1)
    keep = np.arange(stacked.shape[1])[None, :] < counts[:, None]
    return ak.unflatten(stacked[keep], counts)


# ---------------------------------------------------------------- input builders
def common_objects(a):
    """Objects shared by the neutrino regression and the VBF DNN. `a` maps branch name to a
    numpy array over the events to evaluate."""
    o = {}
    o["pair_type"] = np.full(len(a["channelId"]), -1, np.int64)
    for channel, pair_type in PAIR_TYPE.items():
        o["pair_type"][a["channelId"] == channel] = pair_type
    o["is_lep_tau"] = np.isin(a["channelId"], LEPTON_CHANNELS)
    o["res"] = a["Hbb_isValid"].astype(bool)
    o["boost"] = a["boosted_baseline"].astype(bool)
    o["dau1"] = Vec.from_ptetaphim(
        a["tau1_pt"], a["tau1_eta"], a["tau1_phi"], a["tau1_mass"]
    )
    o["dau2"] = Vec.from_ptetaphim(
        a["tau2_pt"], a["tau2_eta"], a["tau2_phi"], a["tau2_mass"]
    )
    # phi of the visible di-tau system: every transverse vector is rotated by -phi_lep
    o["phi_lep"] = np.arctan2(o["dau1"].py + o["dau2"].py, o["dau1"].px + o["dau2"].px)
    o["b1"] = Vec.from_ptetaphim(a["b1_pt"], a["b1_eta"], a["b1_phi"], a["b1_mass"])
    o["b2"] = Vec.from_ptetaphim(a["b2_pt"], a["b2_eta"], a["b2_phi"], a["b2_mass"])
    # the _boosted columns are undefined without a selected fat jet
    fj = [
        np.where(o["boost"], a[f"SelectedFatJet_{v}_boosted"], 0.0)
        for v in ["pt", "eta", "phi", "mass"]
    ]
    o["fatjet"] = Vec.from_ptetaphim(*fj)
    return o


def build_nu_regression_inputs(a, o):
    """cont [N, 49] float32, cat [N, 7] int32, as HHRun3DNNInterface for 2022/2023."""
    phi = o["phi_lep"]
    res, boost = o["res"], o["boost"]
    met_px, met_py = rotate(
        a["met_pt"] * np.cos(a["met_phi"]), a["met_pt"] * np.sin(a["met_phi"]), phi
    )
    dau1, dau2 = o["dau1"].rotated(phi), o["dau2"].rotated(phi)
    b1, b2 = o["b1"].rotated(phi), o["b2"].rotated(phi)
    fatjet = o["fatjet"].rotated(phi)
    htt = dau1 + dau2
    hbb = b1 + b2
    htthbb = htt + hbb
    httfatjet = htt + fatjet
    b1, b2, hbb, htthbb = (v.masked(res) for v in (b1, b2, hbb, htthbb))
    fatjet, httfatjet = (v.masked(boost) for v in (fatjet, httfatjet))

    def tags(leg):
        return [
            np.where(res, a[f"b{leg}_{v}"], NO_BJET_TAG_NU)
            for v in ["btagPNetB", "btagPNetCvB", "btagPNetCvL", "HHbtag"]
        ]

    cont = (
        [met_px, met_py, a["met_covXX"], a["met_covXY"], a["met_covYY"]]
        + dau1.pxpypze()
        + dau2.pxpypze()
        + b1.pxpypze()
        + tags(1)
        + b2.pxpypze()
        + tags(2)
        + fatjet.pxpypze()
        + htt.epxpypz()
        + hbb.epxpypz()
        + htthbb.epxpypz()
        + httfatjet.epxpypz()
    )
    cat = [
        o["pair_type"],
        np.where(o["is_lep_tau"], DM_LEPTON_NU, a["tau1_decayMode"]),
        a["tau2_decayMode"],
        a["tau1_charge"],
        a["tau2_charge"],
        res,
        boost,
    ]
    cont = np.stack([np.asarray(x, np.float64) for x in cont], axis=1)
    return cont.astype(np.float32), np.stack(cat, axis=1).astype(np.int32)


def fox_wolfram_moments(px, py, pz, e):
    """cclub GetJets (src/HHUtils.cc). Jagged inputs, one entry per object. Sums over the object
    pairs i < j of P_l(cos omega_ij) * w_ij with w_s = |p_i||p_j| / (sum_p * sum_p), where
    sum_p * sum_p is the Minkowski square of the summed four-vector (as in cclub, not |p|^2),
    and w_T = pT_i pT_j / (sum_k pT_k)^2. Returns (s_0, T_0, 1_0, s_2) as numpy arrays.
    """
    p = np.sqrt(px**2 + py**2 + pz**2)
    pt = np.sqrt(px**2 + py**2)
    m2_sys = (
        ak.sum(e, axis=1) ** 2
        - ak.sum(px, axis=1) ** 2
        - ak.sum(py, axis=1) ** 2
        - ak.sum(pz, axis=1) ** 2
    )
    sum_pt = ak.sum(pt, axis=1)
    objects = ak.zip({"px": px, "py": py, "pz": pz, "p": p, "pt": pt})
    i, j = ak.unzip(ak.combinations(objects, 2, axis=1))
    cos_omega = (i.px * j.px + i.py * j.py + i.pz * j.pz) / (i.p * j.p)
    w_s = i.p * j.p / m2_sys
    w_t = i.pt * j.pt / sum_pt**2
    legendre_2 = 0.5 * (3.0 * cos_omega**2 - 1.0)
    return (
        ak.to_numpy(ak.sum(w_s, axis=1)).astype(np.float64),
        ak.to_numpy(ak.sum(w_t, axis=1)).astype(np.float64),
        ak.to_numpy(ak.num(w_s, axis=1)).astype(np.float64),
        ak.to_numpy(ak.sum(legendre_2 * w_s, axis=1)).astype(np.float64),
    )


def build_vbf_dnn_inputs(a, o, nu, clean_jets, vbfnet):
    """cat [N, 8] and cont [N, 69] float32 in cclub VBFONNXRuntimeInterface order.
    nu: neutrino regression output [N, 6] (rotated frame). clean_jets: jagged awkward record of
    the clean VBF jets (pt, eta, phi, mass, btagPNetQvG). vbfnet: VBFNET_KEYS -> numpy array.
    """
    phi = o["phi_lep"]
    res, boost = o["res"], o["boost"]
    n = len(phi)

    dau1, dau2 = o["dau1"].rotated(phi), o["dau2"].rotated(phi)
    b1, b2 = o["b1"].rotated(phi), o["b2"].rotated(phi)
    fatjet = o["fatjet"].rotated(phi)
    nu1 = Vec(nu[:, 0], nu[:, 1], nu[:, 2], np.linalg.norm(nu[:, 0:3], axis=1))
    nu2 = Vec(nu[:, 3], nu[:, 4], nu[:, 5], np.linalg.norm(nu[:, 3:6], axis=1))
    htt_regr = dau1 + nu1 + dau2 + nu2
    hbb = b1 + b2  # cclub HHVariables: the b-jet pair outside "boosted" categories
    hh_regr = htt_regr + hbb
    m_chi = hh_regr.mass - (hbb.mass - 125.0) - (htt_regr.mass - 125.0)
    httfatjet_regr = htt_regr + fatjet
    b1, b2, hbb, hh_regr = (v.masked(res) for v in (b1, b2, hbb, hh_regr))
    fatjet, httfatjet_regr = (v.masked(boost) for v in (fatjet, httfatjet_regr))
    m_chi = np.where(res, m_chi, 0.0)
    etaprod_bb = np.where(res, a["b1_eta"] * a["b2_eta"], 0.0)

    def tags(leg):
        return [
            np.where(res, a[f"b{leg}_{v}"], NO_BJET_TAG)
            for v in ["btagPNetB", "btagPNetCvB", "btagPNetCvL", "HHbtag"]
        ]

    # VBF-Net quarks (lab frame) in the VBF-jet slots, ordered by regressed pT
    q1, q2 = (
        Vec(*(vbfnet[f"q{i}_{c}"] for c in ["px", "py", "pz", "E"])) for i in (1, 2)
    )
    q_lead, q_sub = select_by_pt(q1, q2)
    vbf_dr = np.hypot(q_lead.eta - q_sub.eta, delta_phi(q_lead.phi, q_sub.phi))

    # clean VBF jets in decreasing pT: QvG of the first two, the rest with |eta| < 2.5 are the
    # extra central jets of the Fox-Wolfram moments
    jets = clean_jets[ak.argsort(clean_jets.pt, axis=1, ascending=False, stable=True)]
    qvg = ak.fill_none(ak.pad_none(jets.btagPNetQvG, 2, axis=1, clip=True), NO_QVG)
    qvg_lead = ak.to_numpy(qvg[:, 0]).astype(np.float64)
    qvg_sub = ak.to_numpy(qvg[:, 1]).astype(np.float64)
    extra = jets[:, 2:]
    extra = extra[abs(extra.eta) < CENTRAL_ABS_ETA]
    n_extra = ak.to_numpy(ak.num(extra, axis=1))
    extra_p4 = p4_from_ptetaphim(
        *(ak.to_numpy(ak.flatten(extra[v])) for v in ["pt", "eta", "phi", "mass"])
    )

    # Fox-Wolfram objects (rotation invariant, built in the lab frame): the two quarks,
    # b1/b2 if resolved and not boosted, the extra central jets, the fat jet if boosted
    n_b = np.where(res & ~boost, 2, 0)
    n_fj = np.where(boost, 1, 0)
    fw_inputs = []
    for k in range(4):  # px, py, pz, E
        fw_inputs.append(
            ak.concatenate(
                [
                    fixed_to_jagged(
                        [q_lead.pxpypze()[k], q_sub.pxpypze()[k]], np.full(n, 2)
                    ),
                    fixed_to_jagged([o["b1"].pxpypze()[k], o["b2"].pxpypze()[k]], n_b),
                    ak.unflatten(extra_p4[k], n_extra),
                    fixed_to_jagged([o["fatjet"].pxpypze()[k]], n_fj),
                ],
                axis=1,
            )
        )
    fw_s0, fw_t0, fw_10, fw_s2 = fox_wolfram_moments(*fw_inputs)

    q_lead_r, q_sub_r = q_lead.rotated(phi), q_sub.rotated(phi)
    cont = (
        dau1.pxpypze()
        + dau2.pxpypze()
        + b1.pxpypze()
        + tags(1)
        + b2.pxpypze()
        + tags(2)
        + [nu[:, i] for i in range(6)]
        + fatjet.pxpypze()
        + htt_regr.pxpypze()
        + hbb.pxpypze()
        + hh_regr.epxpypz()  # cclub order: E first for this block only
        + httfatjet_regr.pxpypze()
        + q_lead_r.pxpypze()
        + [qvg_lead]
        + q_sub_r.pxpypze()
        + [qvg_sub]
        + [m_chi, vbfnet["mjj"], vbf_dr, etaprod_bb, vbfnet["eta_prod"]]
        + [fw_s0, fw_t0, fw_10, fw_s2]
    )
    cat = [
        o["pair_type"],
        np.where(o["is_lep_tau"], DM_LEPTON_VBF, a["tau1_decayMode"]),
        a["tau2_decayMode"],
        a["tau1_charge"],
        a["tau2_charge"],
        res,
        boost,
        np.ones(n),  # hasVBFAK4: only VBF-Net-accepted events are evaluated
    ]
    cont = np.stack([np.asarray(x, np.float64) for x in cont], axis=1)
    cat = np.stack([np.asarray(x, np.float64) for x in cat], axis=1)
    return cat.astype(np.float32), cont.astype(np.float32)


# ---------------------------------------------------------------- producer
class VBFDNNProducer:
    def __init__(self, cfg, payload_name, era):
        self.cfg = cfg
        self.payload_name = payload_name
        self.era = era
        if list(cfg["columns"]) != OUTPUT_COLUMNS:
            raise RuntimeError(
                f"VBFDNN: columns must be {OUTPUT_COLUMNS} (model output order)"
            )
        self.default_value = float(cfg.get("default_value", -99999.0))
        self.vbfnet = cfg.get("vbfnet_payload", "VBFNet")
        self.head = cfg.get("vbfnet_head", "point")
        self.evaluate = era in cfg.get("eras", [])
        self.vars_to_save = ["FullEventId"]
        if self.evaluate:
            self.vars_to_save += SCALAR_INPUTS + [f"{self.vbfnet}_accepted"]
            self.vars_to_save += [self.vbfnet_column(k) for k in VBFNET_KEYS]
            self.vars_to_save += [CLEAN_JET_PREFIX + v for v in CLEAN_JET_VARS]
            self._load_models()
        else:
            print(f"VBFDNN is not evaluated for {era}: filling default values")

    def vbfnet_column(self, key):
        return f"{self.vbfnet}_{key}_{self.head}"

    def _path(self, path):
        if os.path.isabs(path):
            return path
        return os.path.join(os.environ["ANALYSIS_PATH"], path)

    def _load_models(self):
        import onnxruntime as ort
        import tensorflow as tf

        n_threads = int(self.cfg.get("n_threads", 1))
        try:
            tf.config.threading.set_intra_op_parallelism_threads(n_threads)
            tf.config.threading.set_inter_op_parallelism_threads(n_threads)
        except RuntimeError:
            pass  # TF already initialised in this process
        self._tf = tf
        self.nu_model = tf.saved_model.load(self._path(self.cfg["nu_regression_dir"]))
        self.nu_fn = self.nu_model.signatures["serving_default"]

        model_dir = self._path(self.cfg["model_dir"])
        opts = ort.SessionOptions()
        # as cclub VBFONNXRuntimeInterface: no graph optimisation
        opts.graph_optimization_level = ort.GraphOptimizationLevel.ORT_DISABLE_ALL
        opts.intra_op_num_threads = n_threads
        opts.inter_op_num_threads = 1
        self.sessions = [
            ort.InferenceSession(
                os.path.join(model_dir, f"model_{k}", "model.onnx"),
                opts,
                providers=["CPUExecutionProvider"],
            )
            for k in range(N_FOLDS)
        ]
        for sess in self.sessions:
            names = sorted(i.name for i in sess.get_inputs())
            if names != ["cat_input", "cont_input"]:
                raise RuntimeError(f"VBFDNN: unexpected ONNX inputs {names}")

    def prepare_dfw(self, dfw, dataset):
        if self.evaluate:
            for var in CLEAN_JET_VARS:
                dfw.df = dfw.df.Define(
                    CLEAN_JET_PREFIX + var,
                    f"ROOT::VecOps::RVec<float>(VBFJet_{var}[VBFJet_isClean])",
                )
        return dfw

    def predict_nu(self, cont, cat, batch=100_000):
        tf = self._tf
        out = np.empty((len(cont), 6), np.float32)
        for start in range(0, len(cont), batch):
            sl = slice(start, start + batch)
            pred = self.nu_fn(
                cont_input=tf.constant(cont[sl]), cat_input=tf.constant(cat[sl])
            )
            out[sl] = pred["hbt_ensemble"].numpy()
        return out

    def predict_vbf(self, event, cat, cont):
        out = np.full((len(event), len(OUTPUT_COLUMNS)), np.nan, np.float32)
        fold = event % N_FOLDS
        for k, sess in enumerate(self.sessions):
            sel = fold == k
            if np.any(sel):
                out[sel] = sess.run(
                    ["hbt_ensemble"], {"cat_input": cat[sel], "cont_input": cont[sel]}
                )[0]
        return out

    def selection(self, array):
        """(baseline, checks). baseline: the events the payload is meant for (eTau/muTau/tauTau,
        VBF-Net accepted, a resolved or boosted H->bb candidate). checks: reason -> pass flags
        of the input checks that keep events outside the models' input domain away from them.
        """

        def col(name):
            return ak.to_numpy(array[name])

        channel = col("channelId")
        baseline = (
            np.isin(channel, list(PAIR_TYPE))
            & col(f"{self.vbfnet}_accepted").astype(bool)
            & (col("Hbb_isValid").astype(bool) | col("boosted_baseline").astype(bool))
        )
        tau1_is_lepton = np.isin(channel, LEPTON_CHANNELS)
        checks = {
            "tau decay mode not in {0, 1, 10, 11}": np.isin(
                col("tau2_decayMode"), TAU_DECAY_MODES
            )
            & (tau1_is_lepton | np.isin(col("tau1_decayMode"), TAU_DECAY_MODES)),
            "non-finite MET covariance": np.all(
                [np.isfinite(col(c)) for c in MET_COV], axis=0
            ),
        }
        return baseline, checks

    def evaluation_mask(self, array):
        baseline, checks = self.selection(array)
        return baseline & np.all(list(checks.values()), axis=0)

    def compute(self, array):
        """(mask, scores, cat, cont, nu); the last four only for the events in mask."""
        mask = self.evaluation_mask(array)
        if not np.any(mask):
            return mask, np.empty((0, 3), np.float32), None, None, None
        sel = array[mask]
        a = {k: ak.to_numpy(sel[k]) for k in SCALAR_INPUTS}
        vbfnet = {
            k: ak.to_numpy(sel[self.vbfnet_column(k)]).astype(np.float64)
            for k in VBFNET_KEYS
        }
        clean_jets = ak.zip({v: sel[CLEAN_JET_PREFIX + v] for v in CLEAN_JET_VARS})
        o = common_objects(a)
        nu_cont, nu_cat = build_nu_regression_inputs(a, o)
        nu = self.predict_nu(nu_cont, nu_cat)
        cat, cont = build_vbf_dnn_inputs(
            a, o, nu.astype(np.float64), clean_jets, vbfnet
        )
        scores = self.predict_vbf(a["event"].astype(np.uint64), cat, cont)
        return mask, scores, cat, cont, nu

    def run(self, array):
        n = len(array["FullEventId"])
        scores = np.full((n, len(OUTPUT_COLUMNS)), self.default_value, np.float32)
        if self.evaluate and n > 0:
            mask, sel_scores, _, _, _ = self.compute(array)
            # safety net: a non-finite score is written as the default value
            finite = np.all(np.isfinite(sel_scores), axis=1)
            scores[np.flatnonzero(mask)[finite]] = sel_scores[finite]
            baseline, checks = self.selection(array)
            skipped = [
                f"{int(np.sum(baseline & ~ok))} {reason}"
                for reason, ok in checks.items()
            ] + [f"{int(np.sum(~finite))} non-finite score"]
            print(
                f"VBFDNN: evaluated {int(finite.sum())} / {n} events; "
                f"of the {int(baseline.sum())} baseline events skipped: "
                + ", ".join(skipped)
            )
        out = {"FullEventId": array["FullEventId"]}
        for i, col in enumerate(OUTPUT_COLUMNS):
            out[f"{self.payload_name}_{col}"] = scores[:, i]
        return ak.Array(out)
