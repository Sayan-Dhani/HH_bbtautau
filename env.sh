apply_cmssw_customization_steps() {
    run_cmd mkdir -p HHTools
    run_cmd ln -s "$ANALYSIS_PATH/HHbtag" HHTools/HHbtag
    run_cmd mkdir -p TauAnalysis
    run_cmd ln -s "$ANALYSIS_PATH/ClassicSVfit" TauAnalysis/ClassicSVfit
    run_cmd ln -s "$ANALYSIS_PATH/SVfitTF" TauAnalysis/SVfitTF
    run_cmd mkdir -p HHKinFit2
    run_cmd ln -s "$ANALYSIS_PATH/HHKinFit2" HHKinFit2/HHKinFit2
}

# Models that are not kept in git, downloaded into config/nn_models once and checked against
# their sha256. Source: the public cclub (UZH) repository gitlab.cern.ch/cclubbtautau/AnalysisCore,
# data/DNN_models/HHRun3DNN at commit 5e7d5fb of branch cclub_cmssw15010: the VBF classifier v7
# and the neutrino regression it needs (payload VBFDNN, Analysis/VBFDNNProducer.py).
download_nn_models() {
    local ref="5e7d5fbe09e2cec90a21c81ad7f565f41c1d78f4"
    local api="https://gitlab.cern.ch/api/v4/projects/cclubbtautau%2FAnalysisCore/repository/files"
    local src_dir="data/DNN_models/HHRun3DNN"
    local sha rel src target tmp url got n_failed=0
    while read -r sha rel src; do
        target="$ANALYSIS_PATH/config/nn_models/$rel"
        [ -f "$target" ] && continue
        echo "Downloading config/nn_models/$rel ..."
        tmp="$target.download.$$"
        url="$api/$(echo "$src_dir/$src" | sed 's|/|%2F|g')/raw?ref=$ref&lfs=true"
        got=""
        if mkdir -p "$(dirname "$target")" && curl -sSfL --retry 3 --max-time 600 -o "$tmp" "$url"; then
            got="$(sha256sum < "$tmp")"
            got="${got%% *}"
        fi
        if [ "$got" = "$sha" ]; then
            mv -f "$tmp" "$target"
        else
            rm -f "$tmp"
            echo "ERROR: cannot get config/nn_models/$rel from $url${got:+ (sha256 $got, expected $sha)}"
            n_failed=$((n_failed + 1))
        fi
    done <<EOF
49bc2617982c69c86d6a755a2872302b592bc60b2e3b4b8804eeb0cd66d9e71e vbf_dnn_v7_22-23/config.json vbf_model_v7_22-23/config.json
90816c80394da50c7961173851c73ff110b7b30fac8efa8cf56f510370e466c9 vbf_dnn_v7_22-23/model_0/model.onnx vbf_model_v7_22-23/model_0/model.onnx
e539537f7b1b85a17f71bf62f1704a65cfccfe82e25a1b0569b37b470f745411 vbf_dnn_v7_22-23/model_1/model.onnx vbf_model_v7_22-23/model_1/model.onnx
6462de5a530fdc59470751cab73a0b56e361f9f61c92a0706909349d9208c085 vbf_dnn_v7_22-23/model_2/model.onnx vbf_model_v7_22-23/model_2/model.onnx
1c67ad26fa2a1c333d416ca7eb22be43154ac191e690b2cc8f46dceda5d6f9b4 vbf_dnn_v7_22-23/model_3/model.onnx vbf_model_v7_22-23/model_3/model.onnx
24f2623d70df90e2a2dd3fe0f570e5a3b9e5999dc8e644be6c954f78d5bbc53c vbf_dnn_v7_22-23/model_4/model.onnx vbf_model_v7_22-23/model_4/model.onnx
f5b0f5b5eccd919ea7596c6439bba264e8f617cfdc6574fd81e4b45df2d8b695 nu_regression_v0_22-23/model_0/fingerprint.pb neutrino_regression_model_v0_22-23/model_0/fingerprint.pb
b3117ac0be135e48661a7bdc2535f6d439349b949c1be0b711a9f3a4867e32c8 nu_regression_v0_22-23/model_0/saved_model.pb neutrino_regression_model_v0_22-23/model_0/saved_model.pb
5c7c8faaf892c608d8ecf98a8446857d474b64fa50d0e17d914e95c40fe45bd9 nu_regression_v0_22-23/model_0/variables/variables.data-00000-of-00001 neutrino_regression_model_v0_22-23/model_0/variables/variables.data-00000-of-00001
1d4816aa98810eab7275d950e7cb6b3dc3586b3f825760f39c6c0783c54950f6 nu_regression_v0_22-23/model_0/variables/variables.index neutrino_regression_model_v0_22-23/model_0/variables/variables.index
EOF
    if [ "$n_failed" -gt 0 ]; then
        echo "ERROR: $n_failed file(s) missing in config/nn_models, the VBFDNN payload cannot run; source env.sh again to retry"
        return 1
    fi
}

action() {
    local this_file="$( [ ! -z "$ZSH_VERSION" ] && echo "${(%):-%x}" || echo "${BASH_SOURCE[0]}" )"
    local this_dir="$( cd "$( dirname "$this_file" )" && pwd )"
    local this_file_path="$this_dir/$(basename $this_file)"
    export ANALYSIS_PATH="$this_dir"
    export HH_INFERENCE_PATH="$ANALYSIS_PATH/inference"
    export FLAF_CMSSW_VERSION="CMSSW_16_0_6"
    export FLAF_CMSSW_COMPILER="gcc13"
    # FLAF_PATH defaults to the submodule copy but is respected if pre-set (flaf_dev.sh
    # points it at the edited top-level FLAF in a FLAF_all workspace).
    [ -z "$FLAF_PATH" ] && export FLAF_PATH="$ANALYSIS_PATH/FLAF"
    source "$FLAF_PATH/env.sh" "$this_file_path" "$@"
    # Only for a plain `source env.sh` that loaded the environment: not for the install steps
    # FLAF runs through this file (first argument = the step), and not in a law batch job, which
    # finds the models in its bundle (config/ is packed whole) or in ANALYSIS_PATH.
    if [ -z "$1" ] && [ "${FLAF_ENV_LOADED:-0}" = "1" ] && [ -z "$LAW_JOB_HOME" ] \
        && [ "${FLAF_NO_INSTALL:-0}" != "1" ]; then
        download_nn_models
    fi
}

action "$@"
unset -f apply_cmssw_customization_steps
unset -f download_nn_models
unset -f action
