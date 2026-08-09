% Example matching the blue input cells in pll_design_tool.xlsx.
clear; clc;

fc_kHz = 150;
b = 25;
C1_pF = 100;
N = 75;
Kvco_MHzV = 50;

result = pll_design_analysis(fc_kHz, b, C1_pF, N, Kvco_MHzV, ...
    'Plot', true, 'ExportCsv', 'pll_frequency_response.csv');

fprintf('\n--- Synthesized loop-filter values ---\n');
fprintf('fz             = %.3f kHz\n', result.design.fz_kHz);
fprintf('fp             = %.3f kHz\n', result.design.fp_kHz);
fprintf('C1 / C2 / C3  = %.3f / %.3f / %.3f pF\n', ...
    result.design.C1_pF,result.design.C2_pF,result.design.C3_pF);
fprintf('R1 / R3       = %.3f / %.3f kOhm\n', ...
    result.design.R1_kOhm,result.design.R3_kOhm);
fprintf('Icp            = %.3f uA\n', result.design.Icp_uA);
fprintf('Natural freq.  = %.3f kHz\n', result.design.naturalFrequency_kHz);
fprintf('Damping factor = %.3f\n', result.design.dampingFactor);

fprintf('\n--- Frequency-response metrics ---\n');
fprintf('3rd-order crossover   = %.3f kHz\n', result.metrics.thirdOrderCrossover_kHz);
fprintf('3rd-order phase margin= %.3f deg\n', result.metrics.thirdOrderPhaseMargin_deg);
fprintf('PM at requested fc     = %.3f deg (Excel-compatible check)\n', ...
    result.metrics.phaseMarginAtTargetFc_deg);
fprintf('3rd-order gain peaking= %.3f dB at %.3f kHz\n', ...
    result.metrics.thirdOrderGainPeaking_dB, ...
    result.metrics.thirdOrderPeakFrequency_kHz);
