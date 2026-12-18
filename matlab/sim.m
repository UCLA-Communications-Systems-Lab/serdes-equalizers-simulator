% End-to-end simulation: PRBS data (datagen) -> Butterworth channel
% (channelgen) -> sample once per UI at a per-receiver phase -> white or
% colored noise (awgnnoisegen / colorednoisegen) -> receivers: optionally
% ZF-LE, MMSE-LE, ZF-DFE, MMSE-DFE (zf_le / mmse_le / zf_dfe / mmse_dfe), and
% one PR-MLSE (pr_mlse) per design in prDesigns.
% Each receiver's sampling phase is chosen first by simulated BER at
% phaseSelQ (select_phase); then the measured BER (Q in QsSim) is plotted
% against the matched-filter bound (MFB), and each PR-MLSE shortener's
% measured MSE against its design (theoretical) MSE.
% Run from the matlab/ folder.

close all; clear; clc;

%% Settings
pattern = 'PRBS9Q';                                  % 'PRBS9Q' or 'PRBS13Q'
sps     = 32;                                        % samples per symbol (5/32 ps grid)
f6dBGHz = 100;                                       % Butterworth -6 dB frequency (GHz)
order   = 3;                                         % Butterworth order
Qs      = 1:0.5:7;                                   % Q sweep, sigma = (1/6)/Q per symbol-rate sample (MFB curve)
QsSim   = Qs(Qs <= 5.5);                             % Q points simulated for the receivers
noiseType = 'colored';                               % 'white' (awgnnoisegen) or 'colored' (colorednoisegen)

phaseSelQ      = 4;                                  % Q at which each receiver's sampling phase is chosen
phaseSelBlocks = 5;                                  % noise blocks per phase in the phase selection

targetBitErr = 200;                                  % bit errors required for each receiver at each Q
blockPeriods = 20;                                   % PRBS periods per Monte Carlo block
maxSymbols   = 1e8;                                  % cap per Q point; hitting it marks the point incomplete
guard        = 50;                                   % symbols not counted at each end of a block

runStd    = false;                                   % true: also run ZF-LE, MMSE-LE, ZF-DFE, MMSE-DFE
prLp      = 31;                                      % PR-MLSE prefilter P taps
% PR-MLSE designs, the 5th pr_mlse argument: scalar -> designed (MMSE, monic)
% target of that length (4^(Lq-1) Viterbi states); vector -> fixed target q,
% here [0.3 1 0.3] and the family [a 1 0.5], a = 0.1 .. 0.5.
prDesigns = {3, [0.3; 1; 0.3], [0.1; 1; 0.5], [0.2; 1; 0.5], [0.3; 1; 0.5], ...
             [0.4; 1; 0.5], [0.5; 1; 0.5]};
outSuffix = '_prmlse';                               % appended to the output names

%% Data and channel (32 samples per UI)
% datagen: one PRBS period, held for sps samples and shaped by the SerDes
% impulse response (linear convolution). channelgen: order-3 Butterworth taps.
[yTx, xZoh, hSer] = datagen(pattern);
hCh = channelgen(f6dBGHz, order);
rxLin = conv(yTx, hCh);                              % linear: one period plus the filter tails

% Fold the tails back onto the start: the record becomes one period of the
% periodic signal (circular convolution), so FFT-based receivers are exact.
L  = numel(xZoh);                                    % one period, N*sps samples
rx = rxLin(1:L);
tail = rxLin(L+1:end);
rx(1:numel(tail)) = rx(1:numel(tail)) + tail;

x = xZoh(1:sps:end);                                 % transmitted symbols x_k
N = numel(x);

%% Symbol-rate channel and sampling at every phase (1 sample per UI)
% One held UI through the SerDes shaping and the Butterworth channel gives the
% pulse. Sampling it every sps samples at phase phi gives the symbol-spaced
% channel p_k = pulse(phi + k*sps); sampling rx at the same phase gives
% r_k = sum_m p_m x_{k-m} (circular). Built for every phi = 0..sps-1; only the
% phase within the UI matters (a whole-UI delay just shifts p).
pulse = conv(conv(ones(sps, 1), hSer), hCh);
pAll  = cell(1, sps);                                % pAll{phi+1}: channel taps at phase phi
rAll  = zeros(N, sps);                               % rAll(:, phi+1): received samples at phase phi
for phi = 0:sps-1
    pAll{phi + 1}    = pulse(phi + 1 : sps : end);
    rAll(:, phi + 1) = rx(phi + 1 : sps : end);
    rModel = real(ifft(fft(x) .* fft(pAll{phi + 1}, N)));   % circular conv of x with p
    assert(max(abs(rAll(:, phi + 1) - rModel)) < 1e-12 * max(abs(rx)), ...
        'sampled rx does not match x (*) p at phase %d', phi);
end
[~, iPeak] = max(pulse);
phiPeak = mod(iPeak - 1, sps);                       % phase of the pulse peak (reference only)

%% Receivers and noise
% Every receiver has the common interface xHat = eq(y, p, sigma2) (sigma2 is
% unused by the ZF designs), so the phase selection and the sweep call them
% the same way. All are designed for white noise (MMSE uses sigma^2 as if white).
% rxKeys name the CSV columns; PR-MLSE keys as in ffe_visualize.m: designed
% Lq -> pr_mlse_lq<Lq>, fixed q = [0.1 1 0.5] -> pr_mlse_q01_1_05.
levels = unique(x);                                  % the file's levels, so decisions compare exactly
rxNames = {};  rxKeys = {};  eqs = {};  isAFam = false(1, 0);
if runStd
    rxNames = {'ZF-LE', 'MMSE-LE', 'ZF-DFE', 'MMSE-DFE'}; %#ok<UNRCH>   % reachable when runStd = true
    rxKeys  = {'zf_le', 'mmse_le', 'zf_dfe', 'mmse_dfe'};
    eqs     = {@(y, p, s2) zf_le(y, p, levels), ...
               @(y, p, s2) mmse_le(y, p, s2, levels), ...
               @(y, p, s2) zf_dfe(y, p, levels), ...
               @(y, p, s2) mmse_dfe(y, p, s2, levels)};
    isAFam  = false(1, 4);
end
for i = 1:numel(prDesigns)
    q = prDesigns{i}(:);
    if isscalar(q)                                   % designed target of length q
        rxNames{end+1} = sprintf('PR-MLSE Lq=%d', q); %#ok<SAGROW>
        rxKeys{end+1}  = sprintf('pr_mlse_lq%d', q); %#ok<SAGROW>
    else                                             % fixed target q
        rxNames{end+1} = sprintf('PR-MLSE q=%s', mat2str(q.')); %#ok<SAGROW>
        rxKeys{end+1}  = ['pr_mlse_q' char(strjoin(strrep(string(q.'), '.', ''), '_'))]; %#ok<SAGROW>
    end
    eqs{end+1} = @(y, p, s2) pr_mlse(y, p, s2, prLp, q, levels); %#ok<SAGROW>
    isAFam(end+1) = numel(q) == 3 && isequal(q(2:3), [1; 0.5]); %#ok<SAGROW>   % fixed target [a 1 0.5]
end
nRx  = numel(rxNames);
isPr = startsWith(rxKeys, 'pr_mlse');                % receivers whose shortener MSE is measured

% Plot colors, one per receiver: the [a 1 0.5] family is a sweep in a and gets
% a green gradient (light to dark as a grows, in prDesigns order); the other
% receivers take the default color order. The MFB is black.
rxColors = lines(7);
rxColors = rxColors(mod(cumsum(~isAFam) - 1, 7) + 1, :);
famT = linspace(0, 1, nnz(isAFam)).';
rxColors(isAFam, :) = (1 - famT) * [0.55 0.80 0.35] + famT * [0.00 0.27 0.10];

% Both generators give variance sigma^2 = ((1/6)/Q)^2 per symbol-rate sample;
% colored noise has the spectrum of generate_shaped_noise.m folded to 1 sample/UI.
switch noiseType
    case 'white',   noisegen = @awgnnoisegen;
    case 'colored', noisegen = @colorednoisegen;
    otherwise, error('noiseType must be ''white'' or ''colored''.');
end

%% Sampling phase selection per receiver (simulated BER at phaseSelQ)
% select_phase runs one receiver at every phase on the same phaseSelBlocks noise
% blocks (seeds 1e6 + b, apart from the sweep's seeds) and returns the phase
% with the lowest BER. The phase is then kept for the whole Q sweep (and
% saved as a column of the results table).
selOpts = struct('noisegen', noisegen, 'nBlocks', phaseSelBlocks, ...
    'blockPeriods', blockPeriods, 'guard', guard);
phiSel = zeros(1, nRx);
berSel = zeros(sps, nRx);  errSel = zeros(sps, nRx);
fprintf('Sampling phase selection at Q = %g (%s noise; pulse peak at phase %d):\n', ...
    phaseSelQ, noiseType, phiPeak);
for m = 1:nRx
    tSel = tic;
    [phiSel(m), berSel(:, m), errSel(:, m)] = select_phase(eqs{m}, pAll, rAll, x, phaseSelQ, selOpts);
    fprintf('  %-22s phase %2d: BER %.3e (%4d) | at the pulse peak: %.3e | %.1f s\n', rxNames{m}, ...
        phiSel(m), berSel(phiSel(m) + 1, m), errSel(phiSel(m) + 1, m), berSel(phiPeak + 1, m), toc(tSel));
end
pSel = pAll(phiSel + 1);                             % channel taps per receiver
rSel = num2cell(rAll(:, phiSel + 1), 1);             % received samples per receiver

%% Monte Carlo BER (all receivers)
% Each block: blockPeriods copies of each receiver's periodic r (so the
% circular FFT filtering is exact for the signal) plus fresh noise with
% sigma = (1/6)/Q. The noise is added after sampling, so every receiver gets
% the same noise samples, whatever its phase.
% Noise seed = block index: fresh noise per block, and the same draws at every
% Q (only scaled). Blocks are added until every receiver has targetBitErr bit
% errors (or maxSymbols). The first and last `guard` symbols of each block are
% not counted (the DFE feedback history starts at the top level, the Viterbi
% has an unknown start and a free end, and the noise wraps around the block edge).
grayBits = [0 0; 0 1; 1 1; 1 0];                     % ascending levels -> Gray bits
% bitErrTable(i, j): bit errors when level j is sent and level i is decided
bitErrTable = sum(abs(permute(grayBits, [1 3 2]) - permute(grayBits, [3 1 2])), 3);
[~, idxX] = ismember(x, levels);
idxBlock  = repmat(idxX, blockPeriods, 1);           % true level index per block symbol
counted   = (guard + 1 : blockPeriods * N - guard).'; % scored positions in a block
nPerBlock = numel(counted);

nSim = numel(QsSim);
ber  = nan(nSim, nRx);                               % ber(iQ, receiver)
bitErrAll  = zeros(nSim, nRx);                       % accumulated bit errors (iQ, receiver)
symbolsSim = zeros(nSim, 1);  complete = false(nSim, 1);
% PR-MLSE shortener MSE: measured e_n = z_n - sum_j q_j x_{n-D-j} (true
% symbols, same scored positions as the BER) vs the design value q' R q
% (info.mse, which assumes i.i.d. symbols and white noise). NaN for non-PR receivers.
xBlock    = repmat(x, blockPeriods, 1);              % true symbols per block
mseTheory = nan(nSim, nRx);  mseMeas = nan(nSim, nRx);
fprintf('\nMonte Carlo, %s noise, >= %d bit errors per receiver, %d symbols per block:\n', ...
    noiseType, targetBitErr, blockPeriods * N);
for iQ = 1:nSim
    Q = QsSim(iQ);
    sigma2 = ((1/6) / Q)^2;
    bitErr = zeros(1, nRx);  sqErr = zeros(1, nRx);  nSym = 0;  b = 0;  tStart = tic;
    while min(bitErr) < targetBitErr && nSym < maxSymbols
        b = b + 1;
        n = noisegen(blockPeriods * N, Q, b);        % one noise block, shared by all receivers
        for m = 1:nRx
            yBlock = repmat(rSel{m}, blockPeriods, 1) + n;
            if isPr(m)
                [xHat, z, info] = eqs{m}(yBlock, pSel{m}, sigma2);
                d = real(ifft(fft(xBlock) .* fft([zeros(info.delay, 1); info.q], numel(xBlock))));
                sqErr(m) = sqErr(m) + sum((z(counted) - d(counted)).^2);
                mseTheory(iQ, m) = info.mse;         % design depends only on p and sigma2
            else
                xHat = eqs{m}(yBlock, pSel{m}, sigma2);
            end
            [~, iDec] = ismember(xHat, levels);
            bitErr(m) = bitErr(m) + sum(bitErrTable(sub2ind([4 4], iDec(counted), idxBlock(counted))));
        end
        nSym = nSym + nPerBlock;
    end
    complete(iQ)   = min(bitErr) >= targetBitErr;
    ber(iQ, :)     = bitErr / (2 * nSym);
    bitErrAll(iQ, :) = bitErr;
    symbolsSim(iQ) = nSym;
    mseMeas(iQ, isPr) = sqErr(isPr) / nSym;
    fprintf('  Q %.1f: %9d symbols, %.1f s\n', Q, nSym, toc(tStart));
    for m = 1:nRx
        fprintf('    %-22s BER %.3e (%6d)', rxNames{m}, ber(iQ, m), bitErr(m));
        if isPr(m)
            fprintf(' | MSE meas/theory %.3e / %.3e (%+.2f dB)', mseMeas(iQ, m), ...
                mseTheory(iQ, m), 10*log10(mseMeas(iQ, m) / mseTheory(iQ, m)));
        end
        fprintf('\n');
    end
    if ~complete(iQ)
        warning('Q = %g stopped at maxSymbols before %d bit errors; not plotted.', Q, targetBitErr);
    end
end

%% Matched-filter bound (MFB)
% An isolated symbol through a matched filter: signal ||p||^2 x, noise
% sigma^2 ||p||^2, so the noise relative to the level spacing is
% sigma / ||p||. Half the PAM4 level spacing is 1/6 and sigma = (1/6)/Q, so
% the distance to a threshold in noise standard deviations is a = Q ||p||.
% Exact Gray PAM4 BER for equally likely levels (as src/theory.py):
%   BER_MFB = (3 Qf(a) + 2 Qf(3a) - Qf(5a)) / 4,   Qf(t) = erfc(t/sqrt(2)) / 2
% ||p|| depends on the phase; the bound uses the largest ||p|| over all phases,
% so it bounds every receiver whatever phase it samples at.
% This assumes white noise. With noiseType = 'colored' it is the white-noise
% reference at the same variance, not the true bound for the colored noise.
normAll = cellfun(@norm, pAll);
[normP, iMfb] = max(normAll);
phiMfb = iMfb - 1;
Ex    = mean(x.^2);
Qf    = @(t) erfc(t / sqrt(2)) / 2;
berMfb = @(Q) (3*Qf(Q*normP) + 2*Qf(3*Q*normP) - Qf(5*Q*normP)) / 4;
SNR_MFB_dB = 10*log10(Ex * normP^2 ./ ((1/6) ./ Qs).^2);

if runStd, rxLabel = sprintf('LE/DFE and PR-MLSE (Lp = %d)', prLp); %#ok<UNRCH>
else,      rxLabel = sprintf('PR-MLSE designs (Lp = %d)', prLp);
end
markers = {'^-', 'v-', 's-', 'd-', 'p-', 'h-', 'o-', '>-', '<-', 'x-'};
QFine = linspace(min(Qs), max(Qs), 400);
hBer = figure;
semilogy(QFine, berMfb(QFine), 'k-', 'LineWidth', 1.5, 'DisplayName', 'MFB (theory)');
hold on;
semilogy(Qs, berMfb(Qs), 'ko', 'HandleVisibility', 'off');
for m = 1:nRx
    semilogy(QsSim(complete), ber(complete, m), markers{m}, 'LineWidth', 1.2, 'Color', rxColors(m, :), ...
        'DisplayName', sprintf('%s (simulated, phase %d)', rxNames{m}, phiSel(m)));
end
grid on; box on;
xlabel('Q   (\sigma = (1/6)/Q per symbol-rate sample)'); ylabel('BER');
title({sprintf('%s, Butterworth order %d (-6 dB at %g GHz), %s noise: %s', pattern, order, ...
    f6dBGHz, noiseType, rxLabel), sprintf(['max ||p|| = %.3f (phase %d): SNR_{MFB} = ' ...
    '%.1f .. %.1f dB (white-noise formula)'], normP, phiMfb, SNR_MFB_dB(1), SNR_MFB_dB(end))});
legend('Location', 'southwest');

%% PR-MLSE shortener MSE: measured vs theory
% MSE on a log axis, one color per design (rxColors). The theory q' R q assumes i.i.d.
% symbols and white noise of variance sigma^2; the measured MSE uses the
% actual PRBS symbols and the actual (white or colored) noise. A fixed target
% is not monic, so its absolute MSE depends on the scale of q: compare theory
% with measurement within a design.
% All simulated Q points are plotted: the MSE is accurate even where the BER
% point stopped early.
hMse = figure;
hold on;
for m = find(isPr)
    plot(QsSim, mseTheory(:, m), '-', 'LineWidth', 1.3, 'Color', rxColors(m, :), ...
        'DisplayName', sprintf('%s theory', rxNames{m}));
    plot(QsSim, mseMeas(:, m), markers{m}(1), 'MarkerSize', 8, 'LineWidth', 1.2, ...
        'Color', rxColors(m, :), 'DisplayName', sprintf('%s measured', rxNames{m}));
end
set(gca, 'YScale', 'log');                           % set explicitly: hold on keeps a linear axis
grid on; box on;
xlabel('Q   (\sigma = (1/6)/Q per symbol-rate sample)'); ylabel('MSE');
title({sprintf('%s, Butterworth order %d, %s noise: %s shortener MSE', pattern, order, ...
    noiseType, rxLabel), 'line: theory q^T R q (i.i.d. symbols, white noise); marker: measured mean(e_n^2)'});
legend('Location', 'northeast', 'NumColumns', 2);

%% Save the plots and the results table
% <name>.csv: one row per simulated Q; for each receiver its sampling phase,
% BER and accumulated bit errors; bits = 2 * symbols (counted symbols only);
% for each PR-MLSE the shortener MSE, theory (q' R q) and measured.
% <name>.png: BER vs Q; <name>_mse.png: PR-MLSE MSE vs Q.
outDir = fullfile('..', 'results', 'sim_matlab');
if ~exist(outDir, 'dir'), mkdir(outDir); end
outName = sprintf('ber_vs_q_%s_bw%d_%s%s', lower(pattern), order, noiseType, outSuffix);   % e.g. ber_vs_q_prbs9q_bw3_colored_prmlse
exportgraphics(hBer, fullfile(outDir, [outName '.png']), 'Resolution', 150);
exportgraphics(hMse, fullfile(outDir, [outName '_mse.png']), 'Resolution', 150);

results = table(QsSim(:), (1/6) ./ QsSim(:), symbolsSim, 2 * symbolsSim, complete, ...
    berMfb(QsSim(:)), 'VariableNames', {'Q', 'sigma', 'symbols', 'bits', 'complete', 'ber_mfb'});
for m = 1:nRx
    key = rxKeys{m};
    results.(['phase_' key])      = repmat(phiSel(m), nSim, 1);
    results.(['ber_' key])        = ber(:, m);
    results.(['bit_errors_' key]) = bitErrAll(:, m);
    if isPr(m)
        results.(['mse_theory_' key]) = mseTheory(:, m);
        results.(['mse_meas_' key])   = mseMeas(:, m);
    end
end
writetable(results, fullfile(outDir, [outName '.csv']));
fprintf('Saved %s.png, %s_mse.png and %s.csv in %s\n', outName, outName, outName, outDir);
disp(results);
