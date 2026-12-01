import ROOT
import Analysis.hh_bbtautau as analysis


class VBFNetProducer:
    """Evaluates VBF-Net (regression of the two VBF quarks) once per dataset as an
    AnalysisCacheTask payload. The model is evaluated only in the eras listed in
    `eras`; in the other eras the columns exist but every event is not accepted.

    `input_jets` selects the VBF-jet graph nodes:
      stored (default): every anaTuple VBFJet (pt > 20, |eta| < 5, Tight ID), as in training;
      clean: only the clean VBF jets of defineCleanVBFJets (VBFJet_isClean, config
             `vbf_jet_cleaning`), i.e. nVBFJet and every VBFJet_* input VBF-Net reads are
             redefined to that subset. b1/b2, tau1/tau2 and MET inputs are unchanged.
    """

    def __init__(self, cfg, payload_name, era):
        self.cfg = cfg
        self.payload_name = payload_name
        self.era = era
        self.evaluate = era in cfg.get("eras", [])
        self.input_jets = cfg.get("input_jets", "stored")
        if self.input_jets not in ("stored", "clean"):
            raise RuntimeError(
                f"VBF-Net: input_jets must be stored or clean, got {self.input_jets}"
            )
        if self.evaluate:
            analysis.InitializeVBFNet(
                cfg["vbfnet_dir"],
                cfg["sets"],
                cfg.get("calibrate", True),
                cfg.get("acceptance_gate", True),
            )
        else:
            print(f"VBF-Net is not evaluated for {era}: filling default values")

    def run(self, dfw):
        if self.evaluate and self.input_jets == "clean":
            # VBFJet_isClean / nVBFJetsClean come from PrepareDfForHistograms (histTupleDef.GetDfw)
            jet_branches = [
                str(b)
                for b in ROOT.vbfnet.logicalBranches()
                if str(b).startswith("VBFJet_")
            ]
            for br in jet_branches:
                dfw.df = dfw.df.Redefine(
                    br, f"ROOT::VecOps::RVec<float>({br}[VBFJet_isClean])"
                )
            dfw.df = dfw.df.Redefine("nVBFJet", "int(nVBFJetsClean)")
        dfw.df = analysis.DefineVBFNetColumns(
            dfw.df, self.payload_name, self.cfg["columns"], evaluate=self.evaluate
        )
        dfw.colToSave = [
            f"{self.payload_name}_{col}" for col in self.cfg["columns"]
        ] + ["FullEventId"]
        return dfw
