% FFE of each sim.m receiver at its chosen sampling phase: magnitude response
% (with the channel at that phase, dashed) and the taps.
%   ZF-LE, MMSE-LE, ZF-DFE, MMSE-DFE : FFE = matched filter * W (two-sided)
%   PR-MLSE                          : FFE = prefilter P (causal, prLp taps)
% The phases are read from the sim.m results table for the chosen
% configuration (results/sim_matlab/ber_vs_q_<pattern>_bw<order>_<noise>.csv).
% Run from the matlab/ folder.

close all; clear; clc;

%% Settings
pattern   = 'PRBS9Q';                                % 'PRBS9Q' or 'PRBS13Q'
order     = 3;                                       % Butterworth order (3 or 10)
noiseType = 'white';                               % 'white' or 'colored'
f6dBGHz   = 100;                                     % Butterworth -6 dB frequency (GHz), as in sim.m
sps       = 32;                                      % samples per symbol
baudGHz   = 200;                                     % symbol rate (UI = 5 ps)
designQ   = 4;                                       % Q for the MMSE / PR-MLSE designs (sim.m phaseSelQ)
maxLag    = 20;                                      % LE / DFE: taps shown at lags -maxLag..maxLag
tapThresh = 1e-2;                                    % stem plot: show taps with |tap| >= tapThresh * max|tap|
prLp      = 31;                                      % PR-MLSE prefilter P taps (as in sim.m)
prLq      = 5;                                       % PR-MLSE target taps (as in sim.m)
prFixed   = {[0.3; 1; 0.3], [0.1; 1; 0.5], [0.2; 1; 0.5], [0.3; 1; 0.5], ...
             [0.4; 1; 0.5], [0.5; 1; 0.5]};          % extra PR-MLSEs (sim.m prDesigns run): vector = fixed q, scalar = designed q of that length; {} for none
prFixedRun = '_prmlse';                             % suffix of the PR-MLSE designs sim table (sim.m outSuffix)
forcePhase = [];                                     % [] -> chosen phases from the sim results; a number -> every receiver at that phase

%% Chosen sampling phases (from the sim.m results tables)
% The five standard receivers come from <simName>.csv; the extra PR-MLSE
% designs from <simName><prFixedRun>.csv (keys as in that run, e.g. q = [0.3 1 0.3]
% -> pr_mlse_q03_1_03, Lq = 2 -> pr_mlse_lq2); each must be a design of that
% run. rxTarget{m}: the 5th pr_mlse argument (prLq or a fixed q). The standard
% PR-MLSE column is 'pr_mlse' in older tables and 'pr_mlse_lq<prLq>' in tables
% from the current sim.m.
rxNames  = {'ZF-LE', 'MMSE-LE', 'ZF-DFE', 'MMSE-DFE', 'PR-MLSE'};
rxKeys   = {'zf_le', 'mmse_le', 'zf_dfe', 'mmse_dfe', 'pr_mlse'};
rxTarget = {[], [], [], [], prLq};
isAFam   = false(1, 5);                              % fixed targets [a 1 0.5] (plot colors)
for i = 1:numel(prFixed)
    q = prFixed{i}(:);
    if isscalar(q)                                   % scalar -> designed target of that length
        rxNames{end+1} = sprintf('PR-MLSE Lq=%d', q); %#ok<SAGROW>
        rxKeys{end+1}  = sprintf('pr_mlse_lq%d', q); %#ok<SAGROW>
    else                                             % vector -> fixed target q
        rxNames{end+1} = sprintf('PR-MLSE q=%s', mat2str(q.')); %#ok<SAGROW>
        rxKeys{end+1}  = ['pr_mlse_q' char(strjoin(strrep(string(q.'), '.', ''), '_'))]; %#ok<SAGROW>
    end
    rxTarget{end+1} = q; %#ok<SAGROW>
    isAFam(end+1) = numel(q) == 3 && isequal(q(2:3), [1; 0.5]); %#ok<SAGROW>
end
nRx     = numel(rxNames);
% Plot colors, one per receiver (as in sim.m): the [a 1 0.5] family gets a green
% gradient (light to dark as a grows, in prFixed order); the others take the
% default color order without its green (row 5), which would blend into the family.
rxColors = lines(7);
rxColors = rxColors([1 2 3 4 7 6], :);
rxColors = rxColors(mod(cumsum(~isAFam) - 1, 6) + 1, :);
famT = linspace(0, 1, nnz(isAFam)).';
rxColors(isAFam, :) = (1 - famT) * [0.55 0.80 0.35] + famT * [0.00 0.27 0.10];
simName = sprintf('ber_vs_q_%s_bw%d_%s', lower(pattern), order, noiseType);
simDir  = fullfile('..', 'results', 'sim_matlab');
T = readtable(fullfile(simDir, [simName '.csv']));
if ~isempty(prFixed)
    Tfix = readtable(fullfile(simDir, [simName prFixedRun '.csv']));
end
phiSel = zeros(1, nRx);
for m = 1:nRx
    col = ['phase_' rxKeys{m}];
    if m == 5 && ~ismember(col, T.Properties.VariableNames)
        col = sprintf('phase_pr_mlse_lq%d', prLq);   % current sim.m key for the standard PR-MLSE
    end
    if m <= 5, phiSel(m) = T.(col)(1);               % same phase on every row
    else,      phiSel(m) = Tfix.(col)(1);
    end
end
if ~isempty(forcePhase)                              % thought experiment: same phase for all
    phiSel(:) = forcePhase;
    figTag = sprintf('phase%d', forcePhase);
    fprintf('%s: phases forced to %d for all receivers\n', simName, forcePhase);
else
    figTag = 'chosen';
    fprintf('%s: chosen phases %s\n', simName, ...
        strjoin(compose('%s %d', string(rxNames(:)), phiSel(:)), ', '));
end

%% Symbol-rate channel at each receiver's phase (as in sim.m)
% One held UI through the SerDes shaping and the Butterworth channel gives the
% pulse; sampling it every sps samples from phase phi gives p_k = pulse(phi + k*sps).
% r is the noiseless received period at that phase (x circularly convolved with p),
% the input used in the next section to design each receiver.
[~, xZoh, hSer] = datagen(pattern);
hCh   = channelgen(f6dBGHz, order);
pulse = conv(conv(ones(sps, 1), hSer), hCh);
x     = xZoh(1:sps:end);                             % transmitted symbols x_k
N     = numel(x);
pSel  = cell(1, nRx);                                % pSel{m}: channel taps at receiver m's phase
rSel  = cell(1, nRx);                                % rSel{m}: noiseless samples at that phase
for m = 1:nRx
    pSel{m} = pulse(phiSel(m) + 1 : sps : end);
    rSel{m} = real(ifft(fft(x) .* fft(pSel{m}, N)));
end

%% FFE taps of each receiver
% Each receiver is called once on its noiseless period, only to get the design
% in info. Convention for all FFEs: z_k = sum_lag tap(lag) * r_{k-lag}.
%   LE / DFE : the FFE is MF(D) W(D), a response on the N-point FFT grid
%              (cyclic). Its taps are ifft(MF .* W); index n is lag n, so the
%              negative lags wrap to the end. Kept at lags -maxLag..maxLag.
%   PR-MLSE  : the FFE is the causal prefilter P, lags 0..prLp-1.
% The MMSE designs use sigma^2 at designQ; the ZF designs do not depend on Q.
levels = unique(x);
sigma2 = ((1/6) / designQ)^2;
ffeLag = cell(1, nRx);
ffeTap = cell(1, nRx);
for m = 1:nRx
    y = rSel{m};  p = pSel{m};
    switch rxKeys{m}
        case 'zf_le',    [~, ~, info] = zf_le(y, p, levels);
        case 'mmse_le',  [~, ~, info] = mmse_le(y, p, sigma2, levels);
        case 'zf_dfe',   [~, ~, info] = zf_dfe(y, p, levels);
        case 'mmse_dfe', [~, ~, info] = mmse_dfe(y, p, sigma2, levels);
        otherwise,       [~, ~, info] = pr_mlse(y, p, sigma2, prLp, rxTarget{m}, levels);
    end
    if startsWith(rxKeys{m}, 'pr_mlse')
        ffeLag{m} = (0:prLp-1).';
        ffeTap{m} = info.P;
    else
        wFull = real(ifft(info.MF .* info.W));       % all N taps, cyclic
        ffeLag{m} = (-maxLag:maxLag).';
        ffeTap{m} = wFull(mod(ffeLag{m}, N) + 1);
        lost = 1 - sum(ffeTap{m}.^2) / sum(wFull.^2);   % energy beyond |lag| maxLag
        fprintf('%-8s: %d taps kept, energy beyond |lag| %d: %.1e\n', ...
            rxNames{m}, numel(ffeTap{m}), maxLag, lost);
    end
end

%% Figure 1: magnitude and phase responses, omega = -omegaMax .. omegaMax
% DTFT of the taps, H(omega) = sum_lag tap(lag) exp(-j omega lag), omega in
% rad per symbol (omega = pi is Nyquist, 100 GHz; pi/2 is 50 GHz). Each FFE is
% normalized to 0 dB at DC (taps divided by their sum). The channel at each
% distinct chosen phase is drawn dashed (several receivers may share a phase).
% Phase: unwrapped, shifted by a multiple of 2 pi so it is 0 at DC. A tap delay
% of d UI adds a straight line -d*omega (e.g. LE/DFE main tap at lag -2 -> +2*omega).
omegaMax = pi/2;                                     % plotted range -omegaMax .. omegaMax
nPts  = 2049;                                        % odd, so omega = 0 is on the grid
omega = linspace(-omegaMax, omegaMax, nPts).';
iDC   = (nPts + 1) / 2;                            % index of omega = 0

hResp = figure('Position', [100 100 1100 900]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
axMag = nexttile; hold on;
axPh  = nexttile; hold on;
for m = 1:nRx
    w = ffeTap{m} / sum(ffeTap{m});                  % DC gain 0 dB
    H = exp(-1j * omega * ffeLag{m}.') * w;
    name = sprintf('FFE %s, phase %d', rxNames{m}, phiSel(m));
    plot(axMag, omega/pi, 20*log10(abs(H)), 'LineWidth', 1.5, 'Color', rxColors(m, :), 'DisplayName', name);
    plot(axPh,  omega/pi, phase_from_dc(H, iDC) / pi, 'LineWidth', 1.5, 'Color', rxColors(m, :), 'DisplayName', name);
end
phases = unique(phiSel);
grayLevels = linspace(0, 0.6, numel(phases));
for i = 1:numel(phases)
    p  = pSel{find(phiSel == phases(i), 1)};
    Hc = exp(-1j * omega * (0:numel(p)-1)) * p;
    name = sprintf('channel, phase %d', phases(i));
    plot(axMag, omega/pi, 20*log10(abs(Hc)), '--', 'Color', grayLevels(i) * [1 1 1], ...
        'LineWidth', 1.2, 'DisplayName', name);
    plot(axPh,  omega/pi, phase_from_dc(Hc, iDC) / pi, '--', 'Color', grayLevels(i) * [1 1 1], ...
        'LineWidth', 1.2, 'DisplayName', name);
end
grid(axMag, 'on'); box(axMag, 'on');
xlabel(axMag, '\omega / \pi  (rad per symbol / \pi; 1 = 100 GHz)'); ylabel(axMag, 'magnitude (dB)');
title(axMag, sprintf('FFE (0 dB at DC) and channel at the chosen phase: %s, Butterworth order %d, %s noise', ...
    pattern, order, noiseType));
legend(axMag, 'Location', 'south');
grid(axPh, 'on'); box(axPh, 'on');
xlabel(axPh, '\omega / \pi  (rad per symbol / \pi; 1 = 100 GHz)'); ylabel(axPh, 'phase / \pi');
title(axPh, 'Phase (unwrapped, 0 at DC)');

%% Figure 2: channel (left), FFE taps (middle), channel after the FFE (right), one row per receiver
% Each filter is shifted so its largest tap is at lag 0 (a pure delay; it does
% not change the filter), and only the span from the first to the last tap with
% |tap| >= tapThresh * max|tap| is drawn. All panels share the same x-axis.
% Left: the symbol-spaced channel p at that receiver's phase (the input the FFE sees).
% Right: p * FFE (convolution of all the taps), the channel the slicer / feedback /
% Viterbi sees: ~ a single tap for the LEs, Pc (or G) for the DFEs, ~ q for PR-MLSE.
% Not normalized.
relLag = cell(1, nRx);  relTap = cell(1, nRx);       % FFE (also saved below)
chLag  = cell(1, nRx);  chTap  = cell(1, nRx);       % channel
coLag  = cell(1, nRx);  coTap  = cell(1, nRx);       % channel after the FFE, p * FFE
for m = 1:nRx
    [relLag{m}, relTap{m}] = main_span(ffeLag{m}, ffeTap{m}, tapThresh);
    [chLag{m},  chTap{m}]  = main_span((0:numel(pSel{m})-1).', pSel{m}, tapThresh);
    c    = conv(pSel{m}, ffeTap{m});                 % p lags 0.., FFE lags ffeLag
    cLag = ffeLag{m}(1) + (0:numel(c)-1).';
    [coLag{m}, coTap{m}] = main_span(cLag, c, tapThresh);
end
xMax = max(cellfun(@(l) max(abs(l)), [relLag chLag coLag]));   % common symmetric x-range
orange = [0.85 0.325 0.098];
purple = [0.494 0.184 0.556];
hTaps = figure('Position', [50 50 1800 230 * nRx]);
tiledlayout(nRx, 3, 'TileSpacing', 'compact');
for m = 1:nRx
    nexttile;                                        % left: channel
    stem(chLag{m}, chTap{m}, 'filled', 'MarkerSize', 3, 'Color', orange);
    hold on;
    plot(chLag{m}, chTap{m}, '-', 'Color', orange, 'LineWidth', 1);
    xlim([-xMax - 0.5, xMax + 0.5]);
    grid on; box on;
    ylabel('tap value');
    title(sprintf('Channel p, phase %d (%d taps shown)', phiSel(m), numel(chTap{m})));

    nexttile;                                        % right: FFE
    stem(relLag{m}, relTap{m}, 'filled', 'MarkerSize', 3, 'Color', rxColors(m, :));
    hold on;
    plot(relLag{m}, relTap{m}, '-', 'Color', rxColors(m, :), 'LineWidth', 1);   % connect the taps left to right
    xlim([-xMax - 0.5, xMax + 0.5]);
    grid on; box on;
    title(sprintf('FFE %s, phase %d (%d taps shown, sum %.3f)', rxNames{m}, phiSel(m), ...
        numel(relTap{m}), sum(relTap{m})));

    nexttile;                                        % right: channel after the FFE
    stem(coLag{m}, coTap{m}, 'filled', 'MarkerSize', 3, 'Color', purple);
    hold on;
    plot(coLag{m}, coTap{m}, '-', 'Color', purple, 'LineWidth', 1);
    xlim([-xMax - 0.5, xMax + 0.5]);
    grid on; box on;
    title(sprintf('p * FFE %s: %s', rxNames{m}, mat2str(coTap{m}.', 2)));
end
xlabel(sprintf('tap lag relative to the largest tap (UI); taps >= %g x max shown', tapThresh));

%% Save the shown taps (one CSV per receiver)
% results/ffe_sim_matlab/<simName>/ffe_<rx>_phase<phi>.csv, columns lag, tap:
% lag relative to the largest tap (UI), not normalized,
% z_k = sum_lag tap(lag) * r_{k-lag} up to a delay.
outDir = fullfile('..', 'results', 'ffe_sim_matlab', simName);
if ~exist(outDir, 'dir'), mkdir(outDir); end
for m = 1:nRx
    file = fullfile(outDir, sprintf('ffe_%s_phase%d.csv', rxKeys{m}, phiSel(m)));
    writetable(table(relLag{m}, relTap{m}, 'VariableNames', {'lag', 'tap'}), file);
end
exportgraphics(hResp, fullfile(outDir, ['ffe_response_' figTag '.png']), 'Resolution', 150);
exportgraphics(hTaps, fullfile(outDir, ['ffe_taps_' figTag '.png']), 'Resolution', 150);
fprintf('Saved %d FFE tap files and ffe_response/ffe_taps_%s.png in %s\n', nRx, figTag, outDir);

%% Local functions
function ph = phase_from_dc(H, iDC)
% Unwrapped phase of H, shifted by a multiple of 2 pi so that it is 0 at index
% iDC (omega = 0; H(iDC) is real and positive for the normalized FFE).
ph = unwrap(angle(H));
ph = ph - 2*pi * round(ph(iDC) / (2*pi));
end

function [relLag, relTap] = main_span(lag, tap, thresh)
% Taps from the first to the last with |tap| >= thresh * max|tap|, with the lags
% shifted so the largest tap is at lag 0.
[~, iMain] = max(abs(tap));
big    = find(abs(tap) >= thresh * abs(tap(iMain)));
keep   = big(1) : big(end);
relLag = lag(keep) - lag(iMain);
relTap = tap(keep);
end
