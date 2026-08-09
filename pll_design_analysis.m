function result = pll_design_analysis(fc_kHz, b, C1_pF, N, Kvco_MHzV, varargin)
%PLL_DESIGN_ANALYSIS Design and analyze a passive third-order CP-PLL loop.
%
% result = pll_design_analysis(fc_kHz, b, C1_pF, N, Kvco_MHzV)
% result = pll_design_analysis(..., 'Plot', true, 'ExportCsv', '')
%
% Inputs use the same units as pll_design_tool.xlsx:
%   fc_kHz       target unity-gain frequency, kHz
%   b            pole/zero ratio, fp/fz (must be > 1)
%   C1_pF        main loop-filter capacitor, pF
%   N            feedback divider ratio
%   Kvco_MHzV    VCO gain, MHz/V
%
% Name-value options:
%   Plot          draw frequency-response figures (default: true)
%   ExportCsv     CSV filename for response data (default: no export)
%   Points        number of logarithmic frequency points (default: 2000)
%   FminRatio     minimum frequency / fc (default: 0.01)
%   FmaxRatio     maximum frequency / fc (default: 100)
%
% The implementation follows the equations in pll_design_tool.xlsx and
% requires no Control System Toolbox.

    p = inputParser;
    addParameter(p, 'Plot', true, @(x)islogical(x) && isscalar(x));
    addParameter(p, 'ExportCsv', '', @(x)ischar(x) || isstring(x));
    addParameter(p, 'Points', 2000, @(x)isnumeric(x) && isscalar(x) && x >= 100);
    addParameter(p, 'FminRatio', 0.01, @(x)isnumeric(x) && isscalar(x) && x > 0);
    addParameter(p, 'FmaxRatio', 100, @(x)isnumeric(x) && isscalar(x) && x > 0);
    parse(p, varargin{:});
    opt = p.Results;

    validateattributes(fc_kHz, {'numeric'}, {'real','finite','positive','scalar'});
    validateattributes(b, {'numeric'}, {'real','finite','scalar','>',1});
    validateattributes(C1_pF, {'numeric'}, {'real','finite','positive','scalar'});
    validateattributes(N, {'numeric'}, {'real','finite','positive','scalar'});
    validateattributes(Kvco_MHzV, {'numeric'}, {'real','finite','positive','scalar'});
    if opt.FmaxRatio <= opt.FminRatio
        error('pll:FRange', 'FmaxRatio must be greater than FminRatio.');
    end

    % Component synthesis: equations and units match the Excel workbook.
    fz_kHz = fc_kHz / sqrt(b);
    fp_kHz = fc_kHz * sqrt(b);
    k0 = (2*pi*fc_kHz*1e3)^2 / sqrt((1+b)/(1+1/b));
    pmIdealDeg = atan((b-1)/(2*sqrt(b))) * 180/pi;

    C2_pF = C1_pF / (b-1);
    R1_kOhm = 1e6 / (2*pi*C1_pF*fz_kHz);
    C3_pF = C2_pF;
    R3_kOhm = 0.6 * R1_kOhm;
    fExtra_kHz = 1e6 / (2*pi*R3_kOhm*C3_pF);
    Icp_uA = k0*N*(C1_pF + 2*C2_pF)/Kvco_MHzV * 1e-12;
    fn_kHz = 1e3*sqrt(Kvco_MHzV*Icp_uA/(N*C1_pF))/(2*pi);
    damping = R1_kOhm*C1_pF*fn_kHz*2*pi/2 * 1e-6;

    % SI units for continuous complex-frequency evaluation.
    C1 = C1_pF*1e-12; C2 = C2_pF*1e-12; C3 = C3_pF*1e-12;
    R1 = R1_kOhm*1e3; R3 = R3_kOhm*1e3;
    f_Hz = logspace(log10(opt.FminRatio*fc_kHz*1e3), ...
                    log10(opt.FmaxRatio*fc_kHz*1e3), round(opt.Points));
    w = 2*pi*f_Hz;

    tauZero = R1*C1;
    tauPole = R1*(C1*C2/(C1+C2));
    L2 = -(k0./w.^2).*(1 + 1j*w*tauZero)./(1 + 1j*w*tauPole);

    cSum = C1+C2+C3;
    a2 = R1*R3*C1*C2*C3/cSum;
    a1 = (R1*C1*(C2+C3) + R3*C3*(C1+C2))/cSum;
    L3 = -(k0./w.^2).*(1 + 1j*w*tauZero)./(1 - w.^2*a2 + 1j*w*a1);

    H2 = L2./(1+L2);
    H3 = L3./(1+L3);
    open2_dB = 20*log10(abs(L2));
    open3_dB = 20*log10(abs(L3));
    closed2_dB = 20*log10(abs(H2));
    closed3_dB = 20*log10(abs(H3));
    phase2_deg = unwrap(angle(L2))*180/pi;
    phase3_deg = unwrap(angle(L3))*180/pi;

    [fc2_Hz, pm2_deg] = crossover_metrics(f_Hz, open2_dB, phase2_deg);
    [fc3_Hz, pm3_deg] = crossover_metrics(f_Hz, open3_dB, phase3_deg);
    targetLogF = log10(fc_kHz*1e3);
    targetGain3_dB = interp1(log10(f_Hz),open3_dB,targetLogF,'linear');
    targetPm3_deg = 180 + interp1(log10(f_Hz),phase3_deg,targetLogF,'linear');
    [peak2_dB, iPeak2] = max(closed2_dB);
    [peak3_dB, iPeak3] = max(closed3_dB);

    design = struct( ...
        'fz_kHz',fz_kHz, 'fp_kHz',fp_kHz, 'k0',k0, ...
        'idealPhaseMargin_deg',pmIdealDeg, ...
        'C1_pF',C1_pF, 'C2_pF',C2_pF, 'R1_kOhm',R1_kOhm, ...
        'C3_pF',C3_pF, 'R3_kOhm',R3_kOhm, ...
        'extraPole_kHz',fExtra_kHz, 'Icp_uA',Icp_uA, ...
        'naturalFrequency_kHz',fn_kHz, 'dampingFactor',damping);
    metrics = struct( ...
        'idealCrossover_kHz',fc2_Hz/1e3, ...
        'idealPhaseMargin_deg',pm2_deg, ...
        'thirdOrderCrossover_kHz',fc3_Hz/1e3, ...
        'thirdOrderPhaseMargin_deg',pm3_deg, ...
        'gainAtTargetFc_dB',targetGain3_dB, ...
        'phaseMarginAtTargetFc_deg',targetPm3_deg, ...
        'idealGainPeaking_dB',peak2_dB, ...
        'idealPeakFrequency_kHz',f_Hz(iPeak2)/1e3, ...
        'thirdOrderGainPeaking_dB',peak3_dB, ...
        'thirdOrderPeakFrequency_kHz',f_Hz(iPeak3)/1e3);
    response = table(f_Hz(:), (f_Hz(:)/1e3), open2_dB(:), phase2_deg(:), ...
        closed2_dB(:), open3_dB(:), phase3_deg(:), closed3_dB(:), ...
        'VariableNames', {'Frequency_Hz','Frequency_kHz','OpenLoop2_dB', ...
        'OpenLoop2_Phase_deg','ClosedLoop2_dB','OpenLoop3_dB', ...
        'OpenLoop3_Phase_deg','ClosedLoop3_dB'});
    result = struct('inputs',struct('fc_kHz',fc_kHz,'b',b,'C1_pF',C1_pF, ...
        'N',N,'Kvco_MHzV',Kvco_MHzV), 'design',design, ...
        'metrics',metrics, 'response',response);

    if strlength(string(opt.ExportCsv)) > 0
        writetable(response, char(opt.ExportCsv));
    end
    if opt.Plot
        draw_pll_response(result);
    end
end

function [fc_Hz, pm_deg] = crossover_metrics(f_Hz, gain_dB, phase_deg)
    idx = find(gain_dB(1:end-1).*gain_dB(2:end) <= 0, 1, 'first');
    if isempty(idx)
        fc_Hz = NaN; pm_deg = NaN;
        return;
    end
    x = log10(f_Hz(idx:idx+1));
    g = gain_dB(idx:idx+1);
    xCross = interp1(g, x, 0, 'linear');
    fc_Hz = 10^xCross;
    phaseCross = interp1(x, phase_deg(idx:idx+1), xCross, 'linear');
    pm_deg = 180 + phaseCross;
end

function draw_pll_response(result)
    r = result.response;
    m = result.metrics;
    figure('Color','w','Name','CP-PLL Loop Frequency Response');
    tiledlayout(3,1,'TileSpacing','compact','Padding','compact');

    nexttile;
    semilogx(r.Frequency_kHz,r.OpenLoop2_dB,'--','LineWidth',1.4); hold on;
    semilogx(r.Frequency_kHz,r.OpenLoop3_dB,'LineWidth',1.6);
    yline(0,':k'); grid on;
    ylabel('|L| (dB)');
    legend('without R3/C3','with R3/C3','Location','best');
    title(sprintf('Third-order CP-PLL: PM %.2f deg, peak %.2f dB', ...
        m.thirdOrderPhaseMargin_deg,m.thirdOrderGainPeaking_dB));

    nexttile;
    semilogx(r.Frequency_kHz,r.OpenLoop2_Phase_deg,'--','LineWidth',1.4); hold on;
    semilogx(r.Frequency_kHz,r.OpenLoop3_Phase_deg,'LineWidth',1.6);
    yline(-180,':k'); grid on;
    ylabel('Phase (deg)');

    nexttile;
    semilogx(r.Frequency_kHz,r.ClosedLoop2_dB,'--','LineWidth',1.4); hold on;
    semilogx(r.Frequency_kHz,r.ClosedLoop3_dB,'LineWidth',1.6);
    yline(0,':k'); grid on;
    xlabel('Frequency (kHz)'); ylabel('|H| (dB)');
end
