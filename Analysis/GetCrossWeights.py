import math
import ROOT

if __name__ == "__main__":
    sys.path.append(os.environ["ANALYSIS_PATH"])
# ROOT.gROOT.ProcessLine('#include "include/AnalysisTools.h"')

ROOT.gInterpreter.Declare(
    """
    #include <cmath>
    
    float get_scale_factor_error(const float& effData, const float& effMC, const float& errData, const float& errMC, std::string err_name) {

    float SF_error = 0.;

    if (errData==0. && errMC==0.) {
        //std::cout<<"WARNING : uncertainty on data and MC = 0, for " << err_name << ", can not calculate uncertainty on scale factor. Uncertainty set to 0." << std::endl;
        return 0.;
    }

    if (effData==0. || effMC==0.) {
        //std::cout<<"WARNING : uncertainty on OR and MC = 0, for " << err_name << ",can not calculate uncertainty on scale factor. Uncertainty set to 0." << std::endl;
        return 0.;
    }
    else {
        SF_error = pow((errData/effData),2) + pow((errMC/effMC),2);
        SF_error = pow(SF_error, 0.5)*(effData/effMC);
    }
    return SF_error;
    }

    float SelectCorrectEfficiency(const float& tauDM, const float& effDM0, const float& effDM1, const float& eff3Prong){
        if(tauDM == 0){
            return effDM0;
        }
        if(tauDM == 1){
            return effDM1;
        }
        if(tauDM == 10 || tauDM == 11){
            return eff3Prong;
        }

        return 0.;
    }
    float getCorrectSingleLepWeight(const float& lep1_pt, const float& lep1_eta, const bool& lep1_matching, const float& lep1_weight,const float& lep2_pt, const float& lep2_eta, const bool& lep2_matching, const float& lep2_weight){
        if(lep1_pt > lep2_pt){
            return lep1_matching? lep1_weight : 1.f;
        }
        else if(lep1_pt == lep2_pt){
            if(abs(lep1_eta) < abs(lep2_eta)){
                return lep1_matching? lep1_weight : 1.f;
            }
            else if(abs(lep1_eta) > abs(lep2_eta)){
                return lep2_matching? lep2_weight : 1.f;
            }
        }
        else{
            return lep2_matching? lep2_weight : 1.f;
        }
    throw std::invalid_argument("ERROR: no suitable single lepton candidate");

    }

    float crossTrig_trgSF (const bool HLT_singleEle, const bool HLT_etau, float single_ele_effMc, float ele_leg_effMc, float tau_leg_effMc, float single_ele_effData, float ele_leg_effData, float tau_leg_effData) {
        float weight = 1.f;
        float mceff = 1.f;
        float dataeff = 1.f;

        mceff = HLT_singleEle * single_ele_effMc
                 - HLT_etau * HLT_singleEle * std::min(single_ele_effMc, ele_leg_effMc) * tau_leg_effMc
                 + HLT_etau * ele_leg_effMc * tau_leg_effMc;
        
        dataeff = HLT_singleEle * single_ele_effData
                 - HLT_etau * HLT_singleEle * std::min(single_ele_effData, ele_leg_effData) * tau_leg_effData
                 + HLT_etau * ele_leg_effData * tau_leg_effData;

        if (mceff != 0.f && dataeff != 0.f) {weight = dataeff/ mceff;}
        return weight;
    }

    float orTrgEff (const bool pass_single, const bool pass_cross, float e_single, float e_cross_lep, float e_cross_tau) {
        return pass_single * e_single
               - pass_single * pass_cross * std::min(e_single, e_cross_lep) * e_cross_tau
               + pass_cross * e_cross_lep * e_cross_tau;
    }

    float trgSFerrOR (float effData, float effMC, float effData_up, float effData_dn, float effMC_up, float effMC_dn) {
        if (effData <= 0.f || effMC <= 0.f) return 0.f;
        const float dD = std::max(std::abs(effData_up - effData), std::abs(effData_dn - effData));
        const float dM = std::max(std::abs(effMC_up - effMC), std::abs(effMC_dn - effMC));
        return (effData / effMC) * std::sqrt(std::pow(dD / effData, 2) + std::pow(dM / effMC, 2));
    }

    float singleTrgSFerr (float sf_central, float eff_data, float eff_mc, float eff_data_err, float eff_mc_err) {
        float sferr = 0.f;
        float sferr_sq = 0.f;
        float ratiodata_sq = 0.f;
        float ratiomc_sq = 0.f;
        if (eff_data_err != 0.f && eff_mc_err != 0.f) {
            ratiodata_sq = pow(eff_data_err/eff_data ,2);
            ratiomc_sq = pow(eff_mc_err/eff_mc ,2);
            sferr_sq = pow(sf_central , 2) * (ratiodata_sq + ratiomc_sq);
            sferr = pow(sferr_sq, 0.5); 
        }
        return sferr;
    }
    """
)


def get_scale_factor_error(eff_data, eff_mc, err_data, err_mc):
    SF_error = 0.0

    if err_data == 0.0 and err_mc == 0.0:
        print(
            "WARNING: uncertainty on data and MC = 0, cannot calculate uncertainty on scale factor. Uncertainty set to 0."
        )

    if eff_data == 0.0 or eff_mc == 0.0:
        print(
            "WARNING: efficiency in data or MC = 0, cannot calculate uncertainty on scale factor. Uncertainty set to 0."
        )
        return 0.0
    else:
        SF_error = math.pow((err_data / eff_data), 2) + math.pow((err_mc / eff_mc), 2)
        SF_error = math.sqrt(SF_error) * (eff_data / eff_mc)

    return SF_error


def defineTriggerWeightsErrors(dfBuilder):
    passSingleMu = "SingleMu_region"
    passCrossMuTau = "CrossMuTau_region"
    passSingleEle = "SingleEle_region"
    passCrossEleTau = "CrossEleTau_region"
    # must pass SingleMu_region - Mu leg
    Eff_SL_mu_Data = "eff_data_tau1_Trg_singleMuCentral"
    Eff_SL_mu_MC = "eff_MC_tau1_Trg_singleMuCentral"

    # must pass CrossMuTau_region - Mu leg
    Eff_cross_mu_Data = "eff_data_tau1_Trg_mutau_muCentral"
    Eff_cross_mu_MC = "eff_MC_tau1_Trg_mutau_muCentral"

    # must pass CrossMuTau_region - Tau leg
    Eff_cross_tau_Data = "eff_data_tau2_Trg_mutau_3ProngCentral*eff_data_tau2_Trg_mutau_DM0Central*eff_data_tau2_Trg_mutau_DM1Central"
    Eff_cross_tau_MC = "eff_MC_tau2_Trg_mutau_3ProngCentral*eff_MC_tau2_Trg_mutau_DM0Central*eff_MC_tau2_Trg_mutau_DM1Central"

    # ************************************

    Eff_SL_ele_Data = "eff_data_tau1_Trg_singleEleCentral"
    Eff_SL_ele_MC = "eff_MC_tau1_Trg_singleEleCentral"

    # must pass CrossEleTau_region - Ele leg
    Eff_cross_ele_Data = "eff_data_tau1_Trg_etau_eleCentral"
    Eff_cross_ele_MC = "eff_MC_tau1_Trg_etau_eleCentral"

    for scale in ["Up", "Down"]:
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_ditau_DM0{scale}_rel",
            f"if (HLT_ditau && Legacy_region) {{return (weight_tau1_TrgSF_ditau_ditau_DM0{scale}_rel*weight_tau2_TrgSF_ditau_ditau_DM0{scale}_rel); }}return 1.f;",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_ditau_DM1{scale}_rel",
            f"if (HLT_ditau && Legacy_region) {{return (weight_tau1_TrgSF_ditau_ditau_DM1{scale}_rel*weight_tau2_TrgSF_ditau_ditau_DM1{scale}_rel); }}return 1.f;",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_ditau_3Prong{scale}_rel",
            f"if (HLT_ditau && Legacy_region) {{return (weight_tau1_TrgSF_ditau_ditau_3Prong{scale}_rel*weight_tau2_TrgSF_ditau_ditau_3Prong{scale}_rel); }}return 1.f;",
        )
        # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_singleTau_{scale}_rel", f"if (HLT_singleTau && SingleTau_region && !Legacy_region) {{return (weight_tau1_TrgSF_singleTau{scale}_rel*weight_tau1_TrgSF_singleTau{scale}_rel) ;}} return 1.f;")
        # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_MET{scale}_rel", f"if(HLT_MET && !(SingleTau_region) && !(Legacy_region)) {{return weight_TrgSF_MET{scale}_rel;}} return 1.f;")
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_singleEle{scale}_rel",
            f"if (HLT_singleEle && SingleEle_region) {{return (weight_tau1_TrgSF_singleEle_singleEle{scale}_rel*weight_tau2_TrgSF_singleEle_singleEle{scale}_rel);}} return 1.f;",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_singleMu{scale}_rel",
            f"if (HLT_singleMu && SingleMu_region) {{return (weight_tau1_TrgSF_singleMu_IsoMu24{scale}_rel*weight_tau2_TrgSF_singleMu_IsoMu24{scale}_rel);}} return 1.f;",
        )
        # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_eMu{scale}_rel", f"if (((HLT_singleMu && SingleMu_region) || (HLT_singleEle && SingleEle_region)) && weight_tau1_TrgSF_singleEleCentral!=1.f) {{return (weight_tau1_TrgSF_singleEle{scale}_rel*weight_tau2_TrgSF_singleMu{scale}_rel);}} return 1.f;")
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_eMu{scale}_rel",
            f"if (((HLT_singleMu && SingleMu_region) || (HLT_singleEle && SingleEle_region)) ) {{return (weight_tau1_TrgSF_singleMu_IsoMu24{scale}_rel);}} return 1.f;",
        )

    Eff_SL_mu_Data_Err = (
        "(eff_data_tau2_Trg_singleMuUp-eff_data_tau1_Trg_singleMuCentral)"
    )
    Eff_SL_mu_MC_Err = "(eff_MC_tau2_Trg_singleMuUp-eff_MC_tau1_Trg_singleMuCentral)"
    Err_Data_SL_mu = f"{passSingleMu} * {Eff_SL_mu_Data_Err} - {passCrossMuTau} * {passSingleMu} * ({Eff_cross_mu_Data} > {Eff_SL_mu_Data}) * {Eff_SL_mu_Data_Err} * {Eff_cross_tau_Data}"
    Err_MC_SL_mu = f"{passSingleMu} * {Eff_SL_mu_MC_Err} - {passCrossMuTau} * {passSingleMu} * ({Eff_cross_mu_MC} > {Eff_SL_mu_MC}) * {Eff_SL_mu_MC_Err} * {Eff_cross_tau_MC}"
    # dfBuilder.df = dfBuilder.df.Define(f"Err_Data_SL_mu", Err_Data_SL_mu)
    # dfBuilder.df = dfBuilder.df.Define(f"Err_MC_SL_mu", Err_MC_SL_mu)
    # dfBuilder.df = dfBuilder.df.Define("trigSF_SL_mu_err" , """get_scale_factor_error(Eff_Data_mutau, Eff_MC_mutau, Err_Data_SL_mu, Err_MC_SL_mu, "trigSF_SL_mu_err")""")

    Eff_cross_mu_Data_Err = (
        "(eff_data_tau1_Trg_mutau_muUp - eff_data_tau1_Trg_mutau_muCentral)"
    )
    Eff_cross_mu_MC_Err = (
        "(eff_MC_tau1_Trg_mutau_muUp - eff_MC_tau1_Trg_mutau_muCentral)"
    )
    Err_Data_cross_mu = f"- {passCrossMuTau} * {passSingleMu} * ({Eff_cross_mu_Data} <= {Eff_SL_mu_Data}) * {Eff_cross_mu_Data_Err} * {Eff_cross_tau_Data} + {passCrossMuTau} * {Eff_cross_mu_Data_Err} * {Eff_cross_tau_Data};"
    Err_MC_cross_mu = f"- {passCrossMuTau} * {passSingleMu} * ({Eff_cross_mu_MC} <= {Eff_SL_mu_MC}) * {Eff_cross_mu_MC_Err} * {Eff_cross_tau_MC} + {passCrossMuTau} * {Eff_cross_mu_MC_Err} * {Eff_cross_tau_MC};"
    # dfBuilder.df = dfBuilder.df.Define(f"Err_Data_cross_mu", Err_Data_cross_mu)
    # dfBuilder.df = dfBuilder.df.Define(f"Err_MC_cross_mu", Err_MC_cross_mu)
    # dfBuilder.df = dfBuilder.df.Define(f"trigSF_cross_mu_err", """get_scale_factor_error(Eff_Data_mutau, Eff_MC_mutau, Err_Data_cross_mu, Err_MC_cross_mu,"trigSF_cross_mu_err")""")

    # dfBuilder.df = dfBuilder.df.Define("Eff_Data_mutau_Up", "SelectCorrectEfficiency(tau2_decayMode, eff_data_tau2_Trg_mutau_DM0Up, eff_data_tau2_Trg_mutau_DM1Up, eff_data_tau2_Trg_mutau_3ProngUp)")

    # dfBuilder.df = dfBuilder.df.Define("Eff_MC_mutau_Up", "SelectCorrectEfficiency(tau2_decayMode, eff_MC_tau2_Trg_mutau_DM0Up, eff_MC_tau2_Trg_mutau_DM1Up, eff_MC_tau2_Trg_mutau_3ProngUp)")

    # dfBuilder.df = dfBuilder.df.Define("trigSF_err_dm_mutau", """get_scale_factor_error(Eff_Data_mutau, Eff_MC_mutau, Eff_Data_mutau_Up - Eff_Data_mutau, Eff_MC_mutau_Up - Eff_MC_mutau,"trigSF_err_dm_mutau")""")
    Err_Data_mu = "Err_Data_SL_mu + Err_Data_cross_mu"
    Err_MC_mu = "Err_MC_SL_mu   + Err_MC_cross_mu"
    if dfBuilder.era == "Run2_2016" or dfBuilder.era == "Run2_2016_HIPM":
        Err_Data_mu = "Err_Data_SL_mu"
        Err_MC_mu = "Err_MC_SL_mu"
    # dfBuilder.df = dfBuilder.df.Define("Err_Data_mu", Err_Data_mu)
    # dfBuilder.df = dfBuilder.df.Define("Err_MC_mu", Err_MC_mu)
    # dfBuilder.df = dfBuilder.df.Define("trigSF_mu_err", """get_scale_factor_error(Eff_Data_mutau, Eff_MC_mutau, Err_Data_mu, Err_MC_mu,"trigSF_mu_err")""")

    # if dfBuilder.period == "Run2_2016" or dfBuilder.period == "Run2_2016_HIPM":
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_mu_Up", " 1.f ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_mu_Down", " 1.f ")
    #     dfBuilder.df = dfBuilder.df.Define(
    #         f"weight_trigSF_SL_mu_Up",
    #         "if ((HLT_singleMu) && Legacy_region ) {return weight_tau1_TrgSF_singleMuUp_rel*weight_tau1_TrgSF_singleMuCentral;} return 1.f; ",
    #     )
    #     dfBuilder.df = dfBuilder.df.Define(
    #         f"weight_trigSF_SL_mu_Down",
    #         "if ((HLT_singleMu) && Legacy_region ) {return weight_tau1_TrgSF_singleMuUp_rel*weight_tau1_TrgSF_singleMuCentral;} return 1.f; ",
    #     )
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mu_Up", " 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mu_Down", " 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mutau_tau_Up", "  1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mutau_tau_Down", "  1.f; ")
    # else:
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_mu_Up", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau + trigSF_cross_mu_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_mu_Down", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau - trigSF_cross_mu_err;} return 1.f; ")

    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_SL_mu_Up", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau + trigSF_SL_mu_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_SL_mu_Down", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau - trigSF_SL_mu_err;} return 1.f; ")

    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mu_Up", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau + trigSF_mu_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mu_Down", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau - trigSF_mu_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mutau_tau_Up", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau + trigSF_err_dm_mutau;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_mutau_tau_Down", "if ((HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return weight_HLT_muTau - trigSF_err_dm_mutau;} return 1.f; ")

    # must pass Crossetau_region - Tau leg

    # must pass CrossEleTau_region - Tau leg
    Eff_cross_tau_Data = "eff_data_tau2_Trg_etau_3ProngCentral*eff_data_tau2_Trg_etau_DM0Central*eff_data_tau2_Trg_etau_DM1Central"
    Eff_cross_tau_MC = "eff_MC_tau2_Trg_etau_3ProngCentral*eff_MC_tau2_Trg_etau_DM0Central*eff_MC_tau2_Trg_etau_DM1Central"

    # Eff_cross_tau_Data = "eff_data_tau2_Trg_etauCentral"
    # Eff_cross_tau_MC = "eff_MC_tau2_Trg_etauCentral"
    Eff_SL_ele_Data_Err = (
        "(eff_data_tau2_Trg_singleEleUp-eff_data_tau1_Trg_singleEleCentral)"
    )
    Eff_SL_ele_MC_Err = "(eff_MC_tau2_Trg_singleEleUp-eff_MC_tau1_Trg_singleEleCentral)"
    Err_Data_SL_ele = f"{passSingleEle} * {Eff_SL_ele_Data_Err} - {passCrossEleTau} * {passSingleEle} * ({Eff_cross_ele_Data} > {Eff_SL_ele_Data}) * {Eff_SL_ele_Data_Err} * {Eff_cross_tau_Data}"
    Err_MC_SL_ele = f"{passSingleEle} * {Eff_SL_ele_MC_Err} - {passCrossEleTau} * {passSingleEle} * ({Eff_cross_ele_MC} > {Eff_SL_ele_MC}) * {Eff_SL_ele_MC_Err} * {Eff_cross_tau_MC}"
    # dfBuilder.df = dfBuilder.df.Define(f"Err_Data_SL_ele", Err_Data_SL_ele)
    # dfBuilder.df = dfBuilder.df.Define(f"Err_MC_SL_ele", Err_MC_SL_ele)
    # dfBuilder.df = dfBuilder.df.Define("trigSF_SL_ele_err" , """get_scale_factor_error(Eff_Data_etau, Eff_MC_etau, Err_Data_SL_ele, Err_MC_SL_ele, "trigSF_SL_ele_err")""")

    Eff_cross_ele_Data_Err = (
        "(eff_data_tau1_Trg_etau_eleUp - eff_data_tau1_Trg_etau_eleCentral)"
    )
    Eff_cross_ele_MC_Err = (
        "(eff_MC_tau1_Trg_etau_eleUp - eff_MC_tau1_Trg_etau_eleCentral)"
    )
    Err_Data_cross_ele = f"- {passCrossEleTau} * {passSingleEle} * ({Eff_cross_ele_Data} <= {Eff_SL_ele_Data}) * {Eff_cross_ele_Data_Err} * {Eff_cross_tau_Data} + {passCrossEleTau} * {Eff_cross_ele_Data_Err} * {Eff_cross_tau_Data};"
    Err_MC_cross_ele = f"- {passCrossEleTau} * {passSingleEle} * ({Eff_cross_ele_MC} <= {Eff_SL_ele_MC}) * {Eff_cross_ele_MC_Err} * {Eff_cross_tau_MC} + {passCrossEleTau} * {Eff_cross_ele_MC_Err} * {Eff_cross_tau_MC};"
    # dfBuilder.df = dfBuilder.df.Define(f"Err_Data_cross_ele", Err_Data_cross_ele)
    # dfBuilder.df = dfBuilder.df.Define(f"Err_MC_cross_ele", Err_MC_cross_ele)
    # dfBuilder.df = dfBuilder.df.Define(f"trigSF_cross_ele_err", """get_scale_factor_error(Eff_Data_etau, Eff_MC_etau, Err_Data_cross_ele, Err_MC_cross_ele,"trigSF_cross_ele_err")""")

    # dfBuilder.df = dfBuilder.df.Define("Eff_Data_etau_Up", "SelectCorrectEfficiency(tau2_decayMode, eff_data_tau2_Trg_etau_DM0Up, eff_data_tau2_Trg_etau_DM1Up, eff_data_tau2_Trg_etau_3ProngUp)")

    # dfBuilder.df = dfBuilder.df.Define("Eff_MC_etau_Up", "SelectCorrectEfficiency(tau2_decayMode, eff_MC_tau2_Trg_etau_DM0Up, eff_MC_tau2_Trg_etau_DM1Up, eff_MC_tau2_Trg_etau_3ProngUp)")

    # dfBuilder.df = dfBuilder.df.Define("trigSF_err_dm_etau", """get_scale_factor_error(Eff_Data_etau, Eff_MC_etau, Eff_Data_etau_Up - Eff_Data_etau, Eff_MC_etau_Up - Eff_MC_etau,"trigSF_err_dm_etau")""")
    Err_Data_ele = "Err_Data_SL_ele + Err_Data_cross_ele"
    Err_MC_ele = "Err_MC_SL_ele   + Err_MC_cross_ele"
    if dfBuilder.era == "Run2_2016" or dfBuilder.era == "Run2_2016_HIPM":
        Err_Data_ele = "Err_Data_SL_ele"
        Err_MC_ele = "Err_MC_SL_ele"
    # dfBuilder.df = dfBuilder.df.Define("Err_Data_ele", Err_Data_ele)
    # dfBuilder.df = dfBuilder.df.Define("Err_MC_ele", Err_MC_ele)
    # dfBuilder.df = dfBuilder.df.Define("trigSF_ele_err", """get_scale_factor_error(Eff_Data_etau, Eff_MC_etau, Err_Data_ele, Err_MC_ele,"trigSF_ele_err")""")

    if dfBuilder.era == "Run2_2016" or dfBuilder.era == "Run2_2016_HIPM":
        dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_ele_Up", " 1.f ")
        dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_ele_Down", " 1.f ")
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_trigSF_SL_ele_Up",
            "if ((HLT_singleEle) && Legacy_region ) {return weight_tau1_TrgSF_singleEleUp_rel*weight_tau1_TrgSF_singleEleCentral;} return 1.f; ",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_trigSF_SL_ele_Down",
            "if ((HLT_singleEle) && Legacy_region ) {return weight_tau1_TrgSF_singleEleUp_rel*weight_tau1_TrgSF_singleEleCentral;} return 1.f; ",
        )
        dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_ele_Up", " 1.f; ")
        dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_ele_Down", " 1.f; ")
        dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_etau_tau_Up", "  1.f; ")
        dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_etau_tau_Down", "  1.f; ")
    # else:
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_ele_Up", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau + trigSF_cross_ele_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_cross_ele_Down", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau - trigSF_cross_ele_err;} return 1.f; ")

    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_SL_ele_Up", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau + trigSF_SL_ele_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_SL_ele_Down", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau - trigSF_SL_ele_err;} return 1.f; ")

    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_ele_Up", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau + trigSF_ele_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_ele_Down", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau - trigSF_ele_err;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_etau_tau_Up", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau + trigSF_err_dm_etau;} return 1.f; ")
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_trigSF_etau_tau_Down", "if ((HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return weight_HLT_eTau - trigSF_err_dm_etau;} return 1.f; ")


_TAU_DMS = [0, 1, 10, 11]
# tauTau uses the ditau path only (selection: hist_triggers in config/global.yaml).
# The ditaujet tau-leg online cut (config/Run3_*/triggers.yaml) requires TrigObj filter
# bit 11 ("di-tau"), which the ditaujet path's own tau filter never sets: the bit comes
# from the DoubleTau35 filter. pass_tauTau_ditaujet therefore selects HLT_ditau events on
# the DoubleTau35 turn-on (a tau at 35-40 GeV) rather than ditaujet events, and no SF
# describes them. With the cross flag false, the OR SF reduces to the ditau-only ratio.
# Set this back to "pass_tauTau_ditaujet" once the leg cut is fixed and the anaTuples are
# reproduced (the matching is done at AnaTuple).
_TAUTAU_CROSS_FLAG = "false"
_JET_LEG_TT = (
    "(b1_HasMatching_ditaujet ? eff_{k}_b1_ditaujet_triggerleg_jet_{s}"
    " : (b2_HasMatching_ditaujet ? eff_{k}_b2_ditaujet_triggerleg_jet_{s} : 1.f))"
)
# Inputs of the "single OR cross" efficiency per channel (FLAF leg mapping: tau1 = e/mu).
# inputs: per-leg efficiency templates ({k} = data/mc, {s} = Central/Up/Down);
# combine: how the inputs form e_s (single path), e_l and e_t (the two parts of the cross path);
# sources: nuisance name -> inputs it shifts; sources_dm: nuisances split by tau decay mode.
_TRG_OR_CHANNELS = {
    "eTau": dict(
        flags=("pass_eTau_singleEle", "pass_eTau_etau"),
        inputs=dict(
            es="eff_{k}_tau1_singleEle_triggerleg_e_{s}",
            el="eff_{k}_tau1_etau_triggerleg_e_{s}",
            et="eff_{k}_tau2_etau_triggerleg_tau_{s}",
        ),
        combine=dict(s="{es}", l="{el}", t="{et}"),
        sources=dict(eleg=("es", "el"), tauleg=("et",)),
        sources_dm=dict(tauleg=_TAU_DMS),
        dm_var=dict(tauleg="tau2_decayMode"),
    ),
    "muTau": dict(
        flags=("pass_muTau_singleMu", "pass_muTau_mutau"),
        inputs=dict(
            es="eff_{k}_tau1_singleMu_triggerleg_mu_{s}",
            el="eff_{k}_tau1_mutau_triggerleg_mu_{s}",
            et="eff_{k}_tau2_mutau_triggerleg_tau_{s}",
        ),
        combine=dict(s="{es}", l="{el}", t="{et}"),
        sources=dict(muleg=("es", "el"), tauleg=("et",)),
        sources_dm=dict(tauleg=_TAU_DMS),
        dm_var=dict(tauleg="tau2_decayMode"),
    ),
    "tauTau": dict(
        flags=("pass_tauTau_ditau", _TAUTAU_CROSS_FLAG),
        inputs=dict(
            s1="eff_{k}_tau1_ditau_triggerleg_tau_{s}",
            s2="eff_{k}_tau2_ditau_triggerleg_tau_{s}",
            l1="eff_{k}_tau1_ditaujet_triggerleg_tau_{s}",
            l2="eff_{k}_tau2_ditaujet_triggerleg_tau_{s}",
            j=_JET_LEG_TT,
        ),
        combine=dict(s="{s1}*{s2}", l="{l1}*{l2}", t="{j}"),
        sources=dict(tau1leg=("s1", "l1"), tau2leg=("s2", "l2"), jetleg=("j",)),
        sources_dm=dict(tau1leg=_TAU_DMS, tau2leg=_TAU_DMS),
        dm_var=dict(tau1leg="tau1_decayMode", tau2leg="tau2_decayMode"),
    ),
}


def defineTriggersCentralWeights(dfBuilder):

    if "eTau" in dfBuilder.config["channels_to_consider"]:
        dfBuilder.df = dfBuilder.df.Define(
            "eff_mc_singleEle",
            "(tau1_HasMatching_singleEle && tau2_HasMatching_singleEle) ? "
            "(tau1_pt > tau2_pt ? eff_mc_tau1_singleEle_triggerleg_e_Central : eff_mc_tau2_singleEle_triggerleg_e_Central) : "
            "(tau1_HasMatching_singleEle ? eff_mc_tau1_singleEle_triggerleg_e_Central : (tau2_HasMatching_singleEle ? eff_mc_tau2_singleEle_triggerleg_e_Central : 1.f))",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "eff_data_singleEle",
            "(tau1_HasMatching_singleEle && tau2_HasMatching_singleEle) ? "
            "(tau1_pt > tau2_pt ? eff_data_tau1_singleEle_triggerleg_e_Central : eff_data_tau2_singleEle_triggerleg_e_Central) : "
            "(tau1_HasMatching_singleEle ? eff_data_tau1_singleEle_triggerleg_e_Central : (tau2_HasMatching_singleEle ? eff_data_tau2_singleEle_triggerleg_e_Central : 1.f))",
        )
        # dfBuilder.df = dfBuilder.df.Define(f"eff_data_etau_eleLeg", "tau1_HasMatching_etau ? (tau1_legType == 1 ? eff_data_tau1_etau_triggerleg_e_Central : (tau2_HasMatching_etau ? (tau2_legType == 1 ? eff_data_tau2_etau_triggerleg_e_Central : 1.f) : 1.f)) : 1.f")
        # dfBuilder.df = dfBuilder.df.Define(f"eff_mc_etau_eleLeg", "tau1_HasMatching_etau ? (tau1_legType == 1 ? eff_mc_tau1_etau_triggerleg_e_Central : (tau2_HasMatching_etau ? (tau2_legType == 1 ? eff_mc_tau2_etau_triggerleg_e_Central : 1.f) : 1.f)) : 1.f")
        #### only for etau ele leg is not recommended to match the electron, the bug will be solved in NanoAODv15 --> with the new version you can remove the 2 lines below and uncomment the 2 above
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_data_etau_eleLeg",
            "tau1_legType == Leg::e ? eff_data_tau1_etau_triggerleg_e_Central : (tau2_legType == Leg::e ? eff_data_tau2_etau_triggerleg_e_Central : 1.f)",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_mc_etau_eleLeg",
            "tau1_legType == Leg::e ? eff_mc_tau1_etau_triggerleg_e_Central : (tau2_legType == Leg::e ? eff_mc_tau2_etau_triggerleg_e_Central : 1.f)",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_data_etau_tauLeg",
            "tau1_HasMatching_etau ? (tau1_legType == Leg::tau ? eff_data_tau1_etau_triggerleg_tau_Central : (tau2_HasMatching_etau ? (tau2_legType == Leg::tau ? eff_data_tau2_etau_triggerleg_tau_Central : 1.f) : 1.f)) : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_mc_etau_tauLeg",
            "tau1_HasMatching_etau ? (tau1_legType == Leg::tau ? eff_mc_tau1_etau_triggerleg_tau_Central : (tau2_HasMatching_etau ? (tau2_legType == Leg::tau ? eff_mc_tau2_etau_triggerleg_tau_Central : 1.f) : 1.f)) : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_trgSF_eTau_Central",
            "crossTrig_trgSF(pass_eTau_singleEle, pass_eTau_etau, eff_mc_singleEle, eff_mc_etau_eleLeg, eff_mc_etau_tauLeg, eff_data_singleEle, eff_data_etau_eleLeg, eff_data_etau_tauLeg)",
        )

    if "muTau" in dfBuilder.config["channels_to_consider"]:

        dfBuilder.df = dfBuilder.df.Define(
            "tau1_isMatched_mutau_muLeg",
            "tau1_HasMatching_mutau && tau1_legType == Leg::mu",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "tau2_isMatched_mutau_muLeg",
            "tau2_HasMatching_mutau && tau2_legType == Leg::mu",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "tau1_isMatched_mutau_tauLeg",
            "tau1_HasMatching_mutau && tau1_legType == Leg::tau",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "tau2_isMatched_mutau_tauLeg",
            "tau2_HasMatching_mutau && tau2_legType == Leg::tau",
        )

        dfBuilder.df = dfBuilder.df.Define(
            "eff_mc_singleMu",
            "(tau1_HasMatching_singleMu && tau2_HasMatching_singleMu) ? "
            "(tau1_pt > tau2_pt ? eff_mc_tau1_singleMu_triggerleg_mu_Central : eff_mc_tau2_singleMu_triggerleg_mu_Central) : "
            "(tau1_HasMatching_singleMu ? eff_mc_tau1_singleMu_triggerleg_mu_Central : (tau2_HasMatching_singleMu ? eff_mc_tau2_singleMu_triggerleg_mu_Central : 1.f))",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_data_singleMu",
            "(tau1_HasMatching_singleMu && tau2_HasMatching_singleMu) ? "
            "(tau1_pt > tau2_pt ? eff_data_tau1_singleMu_triggerleg_mu_Central : eff_data_tau2_singleMu_triggerleg_mu_Central) : "
            "(tau1_HasMatching_singleMu ? eff_data_tau1_singleMu_triggerleg_mu_Central : (tau2_HasMatching_singleMu ? eff_data_tau2_singleMu_triggerleg_mu_Central : 1.f))",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "eff_data_mutau_muLeg",
            "tau1_isMatched_mutau_muLeg ? eff_data_tau1_mutau_triggerleg_mu_Central : (tau2_isMatched_mutau_muLeg ? eff_data_tau2_mutau_triggerleg_mu_Central : 1.f)",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "eff_mc_mutau_muLeg",
            "tau1_isMatched_mutau_muLeg ? eff_mc_tau1_mutau_triggerleg_mu_Central : (tau2_isMatched_mutau_muLeg ? eff_mc_tau2_mutau_triggerleg_mu_Central : 1.f)",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "eff_data_mutau_tauLeg",
            "tau1_isMatched_mutau_tauLeg ? eff_data_tau1_mutau_triggerleg_tau_Central : (tau2_isMatched_mutau_tauLeg ? eff_data_tau2_mutau_triggerleg_tau_Central : 1.f)",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "eff_mc_mutau_tauLeg",
            "tau1_isMatched_mutau_tauLeg ? eff_mc_tau1_mutau_triggerleg_tau_Central : (tau2_isMatched_mutau_tauLeg ? eff_mc_tau2_mutau_triggerleg_tau_Central : 1.f)",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_trgSF_muTau_Central",
            "crossTrig_trgSF(pass_muTau_singleMu, pass_muTau_mutau, eff_mc_singleMu, eff_mc_mutau_muLeg, eff_mc_mutau_tauLeg, eff_data_singleMu, eff_data_mutau_muLeg, eff_data_mutau_tauLeg)",
        )

    if "tauTau" in dfBuilder.config["channels_to_consider"]:
        dfBuilder.df = dfBuilder.df.Define(
            "eff_mc_ditau",
            "(tau1_HasMatching_ditau && tau2_HasMatching_ditau) ? eff_mc_tau1_ditau_triggerleg_tau_Central * eff_mc_tau2_ditau_triggerleg_tau_Central : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_data_ditau",
            "(tau1_HasMatching_ditau && tau2_HasMatching_ditau) ? eff_data_tau1_ditau_triggerleg_tau_Central * eff_data_tau2_ditau_triggerleg_tau_Central : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_data_ditaujet_ditauLeg",
            "(tau1_HasMatching_ditaujet && tau2_HasMatching_ditaujet) ? eff_data_tau1_ditaujet_triggerleg_tau_Central * eff_data_tau2_ditaujet_triggerleg_tau_Central : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_mc_ditaujet_ditauLeg",
            "(tau1_HasMatching_ditaujet && tau2_HasMatching_ditaujet) ? eff_mc_tau1_ditaujet_triggerleg_tau_Central * eff_mc_tau2_ditaujet_triggerleg_tau_Central : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_data_ditaujet_jetLeg",
            "(b1_HasMatching_ditaujet && !b2_HasMatching_ditaujet) ? eff_data_b1_ditaujet_triggerleg_jet_Central : (b2_HasMatching_ditaujet && !b1_HasMatching_ditaujet) ? eff_data_b2_ditaujet_triggerleg_jet_Central : (b1_HasMatching_ditaujet && b2_HasMatching_ditaujet) ? eff_data_b1_ditaujet_triggerleg_jet_Central : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"eff_mc_ditaujet_jetLeg",
            "(b1_HasMatching_ditaujet && !b2_HasMatching_ditaujet) ? eff_mc_b1_ditaujet_triggerleg_jet_Central : (b2_HasMatching_ditaujet && !b1_HasMatching_ditaujet) ? eff_mc_b2_ditaujet_triggerleg_jet_Central : (b1_HasMatching_ditaujet && b2_HasMatching_ditaujet) ? eff_mc_b1_ditaujet_triggerleg_jet_Central : 1.f",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_trgSF_tauTau_Central",
            f"crossTrig_trgSF(pass_tauTau_ditau, {_TAUTAU_CROSS_FLAG}, eff_mc_ditau, eff_mc_ditaujet_ditauLeg, eff_mc_ditaujet_jetLeg, eff_data_ditau, eff_data_ditaujet_ditauLeg, eff_data_ditaujet_jetLeg)",
        )

    if "muMu" or "eMu" in dfBuilder.config["channels_to_consider"]:
        dfBuilder.df = dfBuilder.df.Define(
            "eff_mc_muMueMu_singleMu",
            "(tau1_HasMatching_singleMu && tau2_HasMatching_singleMu) ? "
            "(tau1_pt > tau2_pt ? eff_mc_tau1_singleMu_triggerleg_mu_Central : eff_mc_tau2_singleMu_triggerleg_mu_Central) : "
            "(tau1_HasMatching_singleMu ? eff_mc_tau1_singleMu_triggerleg_mu_Central : (tau2_HasMatching_singleMu ? eff_mc_tau2_singleMu_triggerleg_mu_Central : 1.f))",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "eff_data_muMueMu_singleMu",
            "(tau1_HasMatching_singleMu && tau2_HasMatching_singleMu) ? "
            "(tau1_pt > tau2_pt ? eff_data_tau1_singleMu_triggerleg_mu_Central : eff_data_tau2_singleMu_triggerleg_mu_Central) : "
            "(tau1_HasMatching_singleMu ? eff_data_tau1_singleMu_triggerleg_mu_Central : (tau2_HasMatching_singleMu ? eff_data_tau2_singleMu_triggerleg_mu_Central : 1.f))",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "weight_trgSF_muMueMu_Central",
            "eff_data_muMueMu_singleMu/eff_mc_muMueMu_singleMu",
        )

    if "eE" in dfBuilder.config["channels_to_consider"]:
        dfBuilder.df = dfBuilder.df.Define(
            "eff_mc_eE_singleEle",
            "(tau1_HasMatching_singleEle && tau2_HasMatching_singleEle) ? "
            "(tau1_pt > tau2_pt ? eff_mc_tau1_singleEle_triggerleg_e_Central : eff_mc_tau2_singleEle_triggerleg_e_Central) : "
            "(tau1_HasMatching_singleEle ? eff_mc_tau1_singleEle_triggerleg_e_Central : (tau2_HasMatching_singleEle ? eff_mc_tau2_singleEle_triggerleg_e_Central : 1.f))",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "eff_data_eE_singleEle",
            "(tau1_HasMatching_singleEle && tau2_HasMatching_singleEle) ? "
            "(tau1_pt > tau2_pt ? eff_data_tau1_singleEle_triggerleg_e_Central : eff_data_tau2_singleEle_triggerleg_e_Central) : "
            "(tau1_HasMatching_singleEle ? eff_data_tau1_singleEle_triggerleg_e_Central : (tau2_HasMatching_singleEle ? eff_data_tau2_singleEle_triggerleg_e_Central : 1.f))",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "weight_trgSF_eE_Central", "eff_data_eE_singleEle/eff_mc_eE_singleEle"
        )


def defineTriggersWeightsErrors(dfBuilder):
    # effL == eff single trigger, effl == eff crosstrigger lepton leg, efft == eff crosstrigger tau leg
    # dEff_Data_deffL_Data = passSingle - passCross * passSingle * (effL_Data >= effl_Data) * efft_Data_nom
    # dEff_Data_deffl_Data = -passCross * passSingle * (effL_Data >= effL_Data) * efft_Data_nom + passCross * efft_Data_nom
    # dEff_MC_deffL_MC = passSingle - passCross * passSingle * (effL_MC >= effl_MC) * efft_MC_nom
    # dEff_MC_deffl_MC = -passCross * passSingle * (effL_MC >= effL_MC) * efft_MC_nom + passCross * efft_MC_nom
    # Eff_Data_err_up_sq = dEff_Data_deffL_Data**2 * (effL_Data-effL_Data_up)**2 + dEff_Data_deffl_Data**2 * (effl_Data-effl_Data_up)**2
    # Eff_MC_err_up_sq = dEff_MC_deffL_MC**2 * (effL_MC-effL_MC_up)**2 + dEff_MC_deffl_MC**2 * (effl_MC-effl_MC_up)**2
    # SF_err_up = SF * np.sqrt(Eff_Data_err_up_sq**2 / Eff_Data**2 + Eff_MC_err_up_sq**2 / Eff_MC**2)
    # SF_up = SF + SF_err_up

    if "muMu" or "eMu" in dfBuilder.config["channels_to_consider"]:
        for scale in ["Up", "Down"]:
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_mc_muMueMu_singleMu_{scale}",
                f"(tau1_HasMatching_singleMu && tau2_HasMatching_singleMu) ? "
                f"(tau1_pt > tau2_pt ? eff_mc_tau1_singleMu_triggerleg_mu_{scale} : eff_mc_tau2_singleMu_triggerleg_mu_{scale}) : "
                f"(tau1_HasMatching_singleMu ? eff_mc_tau1_singleMu_triggerleg_mu_{scale} : (tau2_HasMatching_singleMu ? eff_mc_tau2_singleMu_triggerleg_mu_{scale} : 1.f))",
            )
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_data_muMueMu_singleMu_{scale}",
                f"(tau1_HasMatching_singleMu && tau2_HasMatching_singleMu) ? "
                f"(tau1_pt > tau2_pt ? eff_data_tau1_singleMu_triggerleg_mu_{scale} : eff_data_tau2_singleMu_triggerleg_mu_{scale}) : "
                f"(tau1_HasMatching_singleMu ? eff_data_tau1_singleMu_triggerleg_mu_{scale} : (tau2_HasMatching_singleMu ? eff_data_tau2_singleMu_triggerleg_mu_{scale} : 1.f))",
            )
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_mc_muMueMu_singleMu_err{scale}",
                f"abs(eff_mc_muMueMu_singleMu_{scale} - eff_mc_muMueMu_singleMu)",
            )
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_data_muMueMu_singleMu_err{scale}",
                f"abs(eff_data_muMueMu_singleMu_{scale} - eff_data_muMueMu_singleMu)",
            )

        for scale1 in ["Up", "Down"]:
            for scale2 in ["Up", "Down"]:

                dfBuilder.df = dfBuilder.df.Define(
                    f"weight_trgSF_muMueMu_err{scale1}{scale2}",
                    f"singleTrgSFerr(weight_trgSF_muMueMu_Central, eff_data_muMueMu_singleMu, eff_mc_muMueMu_singleMu, eff_data_muMueMu_singleMu_err{scale1}, eff_mc_muMueMu_singleMu_err{scale2})",
                )
        dfBuilder.df = dfBuilder.df.Define(
            "weight_trgSF_muMueMu_errMax",
            "ROOT::VecOps::Max(ROOT::RVecD{{weight_trgSF_muMueMu_errUpUp, weight_trgSF_muMueMu_errUpDown, weight_trgSF_muMueMu_errDownUp, weight_trgSF_muMueMu_errDownDown}})",
        )

        dfBuilder.df = dfBuilder.df.Define(
            f"weight_trgSF_muMueMu_Up",
            f"weight_trgSF_muMueMu_Central + weight_trgSF_muMueMu_errMax",
        )
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_trgSF_muMueMu_Down",
            f"weight_trgSF_muMueMu_Central - weight_trgSF_muMueMu_errMax",
        )
        for scale in ["Up", "Down"]:
            dfBuilder.df = dfBuilder.df.Define(
                f"weight_trgSF_muMueMu_{scale}_rel",
                f"weight_trgSF_muMueMu_{scale}/weight_trgSF_muMueMu_Central",
            )

    if "eE" in dfBuilder.config["channels_to_consider"]:
        for scale in ["Up", "Down"]:
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_mc_eE_singleEle_{scale}",
                f"(tau1_HasMatching_singleEle && tau2_HasMatching_singleEle) ? "
                f"(tau1_pt > tau2_pt ? eff_mc_tau1_singleEle_triggerleg_e_{scale} : eff_mc_tau2_singleEle_triggerleg_e_{scale}) : "
                f"(tau1_HasMatching_singleEle ? eff_mc_tau1_singleEle_triggerleg_e_{scale} : (tau2_HasMatching_singleEle ? eff_mc_tau2_singleEle_triggerleg_e_{scale} : 1.f))",
            )
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_data_eE_singleEle_{scale}",
                f"(tau1_HasMatching_singleEle && tau2_HasMatching_singleEle) ? "
                f"(tau1_pt > tau2_pt ? eff_data_tau1_singleEle_triggerleg_e_{scale} : eff_data_tau2_singleEle_triggerleg_e_{scale}) : "
                f"(tau1_HasMatching_singleEle ? eff_data_tau1_singleEle_triggerleg_e_{scale} : (tau2_HasMatching_singleEle ? eff_data_tau2_singleEle_triggerleg_e_{scale} : 1.f))",
            )
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_mc_eE_singleEle_err{scale}",
                f"abs(eff_mc_eE_singleEle_{scale} - eff_mc_eE_singleEle)",
            )
            dfBuilder.df = dfBuilder.df.Define(
                f"eff_data_eE_singleEle_err{scale}",
                f"abs(eff_data_eE_singleEle_{scale} - eff_data_eE_singleEle)",
            )

        for scale1 in ["Up", "Down"]:
            for scale2 in ["Up", "Down"]:
                dfBuilder.df = dfBuilder.df.Define(
                    f"weight_trgSF_eE_err{scale1}{scale2}",
                    f"singleTrgSFerr(weight_trgSF_eE_Central, eff_data_eE_singleEle, eff_mc_eE_singleEle, eff_data_eE_singleEle_err{scale1}, eff_mc_eE_singleEle_err{scale2})",
                )
        dfBuilder.df = dfBuilder.df.Define(
            "weight_trgSF_eE_errMax",
            "ROOT::VecOps::Max(ROOT::RVecD{weight_trgSF_eE_errUpUp, weight_trgSF_eE_errUpDown, weight_trgSF_eE_errDownUp, weight_trgSF_eE_errDownDown})",
        )
        dfBuilder.df = dfBuilder.df.Define(
            "weight_trgSF_eE_Up", "weight_trgSF_eE_Central + weight_trgSF_eE_errMax"
        )
        dfBuilder.df = dfBuilder.df.Define(
            "weight_trgSF_eE_Down", "weight_trgSF_eE_Central - weight_trgSF_eE_errMax"
        )
        for scale in ["Up", "Down"]:
            dfBuilder.df = dfBuilder.df.Define(
                f"weight_trgSF_eE_{scale}_rel",
                f"weight_trgSF_eE_{scale}/weight_trgSF_eE_Central",
            )

    # eTau / muTau / tauTau: SF = eff_data / eff_mc with the "single OR cross" efficiency
    #   eff = S*e_s - S*X*min(e_s, e_l)*e_t + X*e_l*e_t   (S, X = pass_<ch>_<path> flags)
    # built from the per-leg efficiencies eff_{data,mc}_<leg>_<path>_triggerleg_<type>_<scale>
    # (each is 1 when the leg does not apply). Every nuisance shifts only its own legs, in data
    # and MC separately; the SF error is SF * sqrt((dD/effD)^2 + (dM/effM)^2), with d the larger
    # of the Up/Down efficiency shifts. Tau-leg nuisances are split by the decay mode of that tau.
    for ch, cfg in _TRG_OR_CHANNELS.items():
        if ch not in dfBuilder.config["channels_to_consider"]:
            continue
        S, X = cfg["flags"]
        for name, shifted in cfg["sources"].items():
            for dm in cfg["sources_dm"].get(name, [None]):
                tag = name if dm is None else f"{name}_dm{dm}"
                effs = {}
                for kind in ("data", "mc"):
                    for scale in ("Central", "Up", "Down"):
                        legs = {}
                        for slot, leg_expr in cfg["inputs"].items():
                            use = (
                                scale
                                if (scale != "Central" and slot in shifted)
                                else "Central"
                            )
                            if use != "Central" and dm is not None:
                                dm_var = cfg["dm_var"][name]
                                legs[slot] = (
                                    f"({dm_var} == {dm} ? {leg_expr.format(k=kind, s=use)}"
                                    f" : {leg_expr.format(k=kind, s='Central')})"
                                )
                            else:
                                legs[slot] = leg_expr.format(k=kind, s=use)
                        col = f"trgEffOR_{ch}_{tag}_{kind}_{scale}"
                        dfBuilder.df = dfBuilder.df.Define(
                            col,
                            f"orTrgEff({S}, {X}, {cfg['combine']['s'].format(**legs)}, "
                            f"{cfg['combine']['l'].format(**legs)}, {cfg['combine']['t'].format(**legs)})",
                        )
                        effs[(kind, scale)] = col
                err = f"trgSFerr_{ch}_{tag}"
                dfBuilder.df = dfBuilder.df.Define(
                    err,
                    "trgSFerrOR({}, {}, {}, {}, {}, {})".format(
                        effs[("data", "Central")],
                        effs[("mc", "Central")],
                        effs[("data", "Up")],
                        effs[("data", "Down")],
                        effs[("mc", "Up")],
                        effs[("mc", "Down")],
                    ),
                )
                for scale, sign in (("Up", "+"), ("Down", "-")):
                    dfBuilder.df = dfBuilder.df.Define(
                        f"weight_trgSF_{ch}_{tag}_{scale}",
                        f"weight_trgSF_{ch}_Central {sign} {err}",
                    )
                    dfBuilder.df = dfBuilder.df.Define(
                        f"weight_trgSF_{ch}_{tag}_{scale}_rel",
                        f"weight_trgSF_{ch}_Central != 0 ? weight_trgSF_{ch}_{tag}_{scale}/weight_trgSF_{ch}_Central : 1.f",
                    )


def defineTriggerWeights(dfBuilder):  # needs application region def

    # *********************** tauTau ***********************
    if "tauTau" in dfBuilder.config["channels_to_consider"]:
        # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_diTau", "if (HLT_ditau && tauTau && Legacy_region) {return (weight_tau1_TrgSF_ditau_3ProngCentral*weight_tau1_TrgSF_ditau_DM0Central*weight_tau1_TrgSF_ditau_DM1Central*weight_tau2_TrgSF_ditau_3ProngCentral*weight_tau2_TrgSF_ditau_DM0Central*weight_tau2_TrgSF_ditau_DM1Central); }return 1.f;")
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_diTau",
            "if (HLT_ditau && tauTau && Legacy_region) {return (weight_tau1_TrgSF_ditau_Central*weight_tau2_TrgSF_ditau_Central); }return 1.f;",
        )
    # *********************** singleTau ***********************
    # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_singleTau", "if (HLT_singleTau && SingleTau_region && !Legacy_region) {return (weight_tau1_TrgSF_singleTauCentral*weight_tau2_TrgSF_singleTauCentral) ;} return 1.f;")
    # if 'tauTau' in dfBuilder.config['channels_to_consider'] or 'muTau' in dfBuilder.config['channels_to_consider'] or 'eTau' in dfBuilder.config['channels_to_consider']  :
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_singleTau", "if (HLT_singleTau && (tauTau || eTau || muTau ) && SingleTau_region && !(Legacy_region)) {return getCorrectSingleLepWeight(tau1_pt, tau1_eta, tau1_HasMatching_singleTau, weight_tau1_TrgSF_singleTauCentral,tau2_pt, tau2_eta, tau2_HasMatching_singleTau, weight_tau2_TrgSF_singleTauCentral); } return 1.f;")
    # *********************** MET ***********************
    # if 'tauTau' in dfBuilder.config['channels_to_consider'] or 'muTau' in dfBuilder.config['channels_to_consider'] or 'eTau' in dfBuilder.config['channels_to_consider']  :
    #     dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_MET", "if (HLT_MET && (tauTau || eTau || muTau ) && !(SingleTau_region) && !(Legacy_region)) { return (weight_TrgSF_METCentral) ;} return 1.f;")
    # *********************** singleEle ***********************
    # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_singleEle", "if (HLT_singleEle && SingleEle_region) {return weight_tau1_TrgSF_singleEleCentral*weight_tau2_TrgSF_singleEleCentral ;} return 1.f;")
    if "eE" in dfBuilder.config["channels_to_consider"]:
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_singleEle",
            "if (HLT_singleEle && SingleEle_region && eE) {return getCorrectSingleLepWeight(tau1_pt, tau1_eta, tau1_HasMatching_singleEle, weight_tau1_TrgSF_singleEle_Central,tau2_pt, tau2_eta, tau2_HasMatching_singleEle, weight_tau2_TrgSF_singleEle_Central) ;} return 1.f;",
        )
    # *********************** singleMu ***********************
    # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_singleMu", "if (HLT_singleMu && SingleMu_region) {return weight_tau1_TrgSF_singleMuCentral*weight_tau2_TrgSF_singleMuCentral ;} return 1.f;")
    if "muMu" in dfBuilder.config["channels_to_consider"]:
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_singleMu",
            "if (HLT_singleMu && SingleMu_region && muMu) {return getCorrectSingleLepWeight(tau1_pt, tau1_eta, tau1_HasMatching_singleMu, weight_tau1_TrgSF_singleMu_Central,tau2_pt, tau2_eta, tau2_HasMatching_singleMu, weight_tau2_TrgSF_singleMu_Central) ;} return 1.f;",
        )
    # *********************** singleLepPerEMu ***********************
    if "eMu" in dfBuilder.config["channels_to_consider"]:
        # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_eMu", "if (((HLT_singleMu && SingleMu_region) || (HLT_singleEle && SingleEle_region)) && weight_tau1_TrgSF_singleEleCentral!=1.f && eMu) {return (weight_tau1_TrgSF_singleEleCentral*weight_tau2_TrgSF_singleMuCentral);} return 1.f;")
        dfBuilder.df = dfBuilder.df.Define(
            f"weight_HLT_eMu",
            "if (((HLT_singleMu && SingleMu_region) ) && eMu) {return (weight_tau1_TrgSF_singleMu_Central);} return 1.f;",
        )
    # dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_muE", f"if (((HLT_singleMu && SingleMu_region) || (HLT_singleEle && SingleEle_region)) && weight_tau2_TrgSF_singleEleCentral!=1.f) return (weight_tau2_TrgSF_singleEleCentral*weight_tau1_TrgSF_singleMuCentral); return 1.f;")

    if "muTau" in dfBuilder.config["channels_to_consider"]:

        # *********************** muTau ***********************
        passSingleLep = "SingleMu_region"
        passCrossLep = "CrossMuTau_region"
        # must pass SingleMu_region - Mu leg
        Eff_SL_mu_Data = "eff_data_tau1_Trg_singleMuCentral"
        Eff_SL_mu_MC = "eff_MC_tau1_Trg_singleMuCentral"

        # must pass CrossMuTau_region - Mu leg
        Eff_cross_mu_Data = "eff_data_tau1_Trg_mutau_muCentral"
        Eff_cross_mu_MC = "eff_MC_tau1_Trg_mutau_muCentral"

        # must pass CrossMuTau_region - Tau leg
        Eff_cross_tau_Data = "eff_data_tau2_Trg_mutau_3ProngCentral*eff_data_tau2_Trg_mutau_DM0Central*eff_data_tau2_Trg_mutau_DM1Central"
        Eff_cross_tau_MC = "eff_MC_tau2_Trg_mutau_3ProngCentral*eff_MC_tau2_Trg_mutau_DM0Central*eff_MC_tau2_Trg_mutau_DM1Central"
        # efficiency expression
        Eff_Data_expression_mu = f"{passSingleLep} * {Eff_SL_mu_Data} - {passCrossLep} * {passSingleLep} * std::min({Eff_cross_mu_Data}, {Eff_SL_mu_Data}) * {Eff_cross_tau_Data} + {passCrossLep} * {Eff_cross_mu_Data} * {Eff_cross_tau_Data};"
        Eff_MC_expression_mu = f"{passSingleLep} * {Eff_SL_mu_MC}   - {passCrossLep} * {passSingleLep} * std::min({Eff_cross_mu_MC}  , {Eff_SL_mu_MC})   * {Eff_cross_tau_MC}   + {passCrossLep} * {Eff_cross_mu_MC} * {Eff_cross_tau_MC};"

        # dfBuilder.df = dfBuilder.df.Define(f"Eff_Data_mutau", Eff_Data_expression_mu)
        # dfBuilder.df = dfBuilder.df.Define(f"Eff_MC_mutau", Eff_MC_expression_mu)
        # weight_muTau_expression = "if ( (HLT_singleMu || HLT_mutau) && Legacy_region && Eff_MC_mutau!=0) {return static_cast<float>(Eff_Data_mutau/Eff_MC_mutau);} return 1.f;"
        weight_muTau_expression = "if ( (HLT_singleMu || HLT_mutau) && Legacy_region) {return (weight_tau1_TrgSF_singleMu_Central);} return 1.f;"
        if dfBuilder.era == "Run2_2016" or dfBuilder.era == "Run2_2016_HIPM":
            weight_muTau_expression = "if (HLT_singleMu && SingleMu_region) {return (weight_tau1_TrgSF_singleMuCentral ) ;} return 1.f; "
        dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_muTau", weight_muTau_expression)

    # *********************** etau ***********************
    if "eTau" in dfBuilder.config["channels_to_consider"]:

        passSingleLep = "SingleEle_region"
        passCrossLep = "CrossEleTau_region"
        # must pass SingleEle_region - Mu leg
        Eff_SL_ele_Data = "eff_data_tau1_Trg_singleEleCentral"
        Eff_SL_ele_MC = "eff_MC_tau1_Trg_singleEleCentral"

        # must pass CrossEleTau_region - Mu leg
        Eff_cross_ele_Data = "eff_data_tau1_Trg_etau_eleCentral"
        Eff_cross_ele_MC = "eff_MC_tau1_Trg_etau_eleCentral"

        # must pass CrossEleTau_region - Tau leg
        Eff_cross_tau_Data = "eff_data_tau2_Trg_etau_3ProngCentral*eff_data_tau2_Trg_etau_DM0Central*eff_data_tau2_Trg_etau_DM1Central"
        Eff_cross_tau_MC = "eff_MC_tau2_Trg_etau_3ProngCentral*eff_MC_tau2_Trg_etau_DM0Central*eff_MC_tau2_Trg_etau_DM1Central"
        # efficiency expression
        Eff_Data_expression_ele = f"{passSingleLep} * {Eff_SL_ele_Data} - {passCrossLep} * {passSingleLep} * std::min({Eff_cross_ele_Data}, {Eff_SL_ele_Data}) * {Eff_cross_tau_Data} + {passCrossLep} * {Eff_cross_ele_Data} * {Eff_cross_tau_Data};"
        Eff_MC_expression_ele = f"{passSingleLep} * {Eff_SL_ele_MC}   - {passCrossLep} * {passSingleLep} * std::min({Eff_cross_ele_MC}  , {Eff_SL_ele_MC})   * {Eff_cross_tau_MC}   + {passCrossLep} * {Eff_cross_ele_MC} * {Eff_cross_tau_MC};"

        # dfBuilder.df = dfBuilder.df.Define(f"Eff_Data_etau", Eff_Data_expression_ele)
        # dfBuilder.df = dfBuilder.df.Define(f"Eff_MC_etau", Eff_MC_expression_ele)
        # weight_eleTau_expression = "if ( (HLT_singleEle || HLT_etau) && Legacy_region && Eff_MC_etau!=0) {return static_cast<float>(Eff_Data_etau/Eff_MC_etau);} return 1.f;"
        weight_eleTau_expression = "if ( (HLT_singleEle || HLT_etau) && Legacy_region) {return (weight_tau1_TrgSF_singleEle_Central);} return 1.f;"
        if dfBuilder.era == "Run2_2016" or dfBuilder.era == "Run2_2016_HIPM":
            weight_eleTau_expression = "if (HLT_singleEle && SingleEle_region) {return (weight_tau1_TrgSF_singleEleCentral ) ;} return 1.f; "
        dfBuilder.df = dfBuilder.df.Define(f"weight_HLT_eTau", weight_eleTau_expression)


def defineTotalTriggerWeight(dfBuilder):
    dfBuilder.df = dfBuilder.df.Define(
        f"weight_trg_tauTau",
        """if (HLT_ditau && Legacy_region) { return weight_HLT_diTau; }if (HLT_singleTau && SingleTau_region && !Legacy_region){ return weight_HLT_singleTau; } if (HLT_MET && !(SingleTau_region) && !(Legacy_region)){ return weight_HLT_MET ; }return 1.f;""",
    )
    dfBuilder.df = dfBuilder.df.Define(
        f"weight_trg_muTau",
        """if ((HLT_singleMu || HLT_mutau) && Legacy_region) { return weight_HLT_muTau; }if (HLT_singleTau && SingleTau_region && !Legacy_region){ return weight_HLT_singleTau; } if (HLT_MET && !(SingleTau_region) && !(Legacy_region)){ return weight_HLT_MET ; }return 1.f;""",
    )
    dfBuilder.df = dfBuilder.df.Define(
        f"weight_trg_eTau",
        """if ((HLT_singleEle || HLT_etau) && Legacy_region) { return weight_HLT_eTau; }if (HLT_singleTau && SingleTau_region && !Legacy_region){ return weight_HLT_singleTau; } if (HLT_MET && !(SingleTau_region) && !(Legacy_region)){ return weight_HLT_MET ; }return 1.f;""",
    )
    dfBuilder.df = dfBuilder.df.Define(
        f"weight_trg_eE",
        "if (HLT_singleEle && SingleEle_region) {return weight_HLT_singleEle ;} return 1.f;",
    )
    dfBuilder.df = dfBuilder.df.Define(
        f"weight_trg_muMu",
        "if (HLT_singleMu && SingleMu_region) {return weight_HLT_singleMu ;} return 1.f;",
    )
    # dfBuilder.df = dfBuilder.df.Define(f"weight_trg_eMu", "if (((HLT_singleMu && SingleMu_region) || (HLT_singleEle && SingleEle_region)) && weight_tau1_TrgSF_singleEleCentral!=1.f) {return (weight_tau1_TrgSF_singleEleCentral*weight_tau2_TrgSF_singleMuCentral);} return 1.f;")
    dfBuilder.df = dfBuilder.df.Define(
        f"weight_trg_eMu",
        "if (((HLT_singleMu && SingleMu_region) || (HLT_singleEle && SingleEle_region)) ) {return (weight_tau1_TrgSF_singleMuCentral);} return 1.f;",
    )
