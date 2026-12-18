function [xHat, z, info] = pr_mlse(r, h, sigma2, Lp, Lq, levels)
% PR_MLSE  Partial-response MLSE: MMSE FFE P and monic target Q (q_0 = 1),
% designed jointly, followed by a Viterbi detector on the short target Q.
%   [xHat, z, info] = pr_mlse(r, h, sigma2, Lp, Lq, levels)
%   r      : received sequence r_k, one sample per symbol, r = h * x + n
%   h      : symbol-spaced channel taps h_k, h(1) at lag 0
%   sigma2 : noise variance per sample (the design assumes white noise)
%   Lp     : FFE P length in taps (default 31; Lp = 2M+1 in the derivation)
%   Lq     : target Q, one of two modes:
%            scalar -> target length in taps (default 5); Q is designed
%                      together with P (MMSE, monic: q_0 = 1)
%            vector -> fixed target Q = Lq(:), used as given (not made monic
%                      or rescaled; its scale sets the z levels); only P and
%                      the delay are designed, e.g. [1; 1] for 1 + D
%            The Viterbi has 4^(Lq-1) states (memory Lq-1).
%   levels : PAM levels (default stored PAM4 [-0.5 -1/6 1/6 0.5])
%   xHat   : decisions x̂_k, aligned with x (xHat(k) estimates x_k)
%   z      : FFE output z = R P, z_k ~ d_k = sum_j q_j x_{k-Delta-j} + e_k
%   info   : design quantities (P, Q, Delta, J, ...)
%
% Notation and design follow docs/pr_mlse/pr_mlse_derivation.pdf:
%   P = [p_{-M} .. p_M]' (Lp x 1)   FFE; code tap P(i+1) is p_{i-M}, and
%                                   z_k = sum_i P(i+1) r_{k-i} (output delayed by M)
%   Q = [q_0 .. q_{Lq-1}]' (Lq x 1) target, d = X Q, error e = z - d
%   Es = E[x_k^2], Delta = decision delay, [X]_{k,j} = x_{k-Delta-j}
%   Phi_rr = E[r_k r_k'], Phi_rx = E[r_k x_k'], Phi_xx = Es I (white symbols)
%   B = Phi_xx - Phi_rx' Phi_rr^-1 Phi_rx (Sec. 7, statistical form of B/N)
%   P = Phi_rr^-1 Phi_rx Q (Prop. 1), J = Q' B Q (eq. Jq)
% Difference from the derivation: the constraint on Q. Prop. 2 uses ||Q|| = 1
% (Q = minimum eigenvector of B); here Q is monic, q_0 = 1, which gives
%   Q = B^-1 e_1 / (e_1' B^-1 e_1),   J_min = 1 / [B^-1]_{1,1}.
% The unit-norm optimum is a smooth low-pass target (e.g. [0.23 0.51 0.61 0.51
% 0.23] on the order-3 Butterworth channel) with a near-null at Nyquist, so some
% Viterbi error events are almost invisible: lower J but far worse BER (SER 0.38
% vs 3.3e-3 at Q = 4). The monic constraint keeps the cursor tap at 1.
% Choices the derivation leaves open, as made here:
%   - Phi_rr and Phi_rx come from the known channel h and sigma2 (white noise):
%     Phi_rr = Es G G' + sigma2 I, Phi_rx = Es G(:, Delta+1 : Delta+Lq), with G the
%     Lp x (Lp+Lh-1) channel convolution matrix (named G, not the PDF's H = R' X).
%   - Delta is swept over every valid value and the smallest J is kept.
%   - The FFE is applied by FFT over the whole record (circular, the cyclic
%     extension of the simulator); decisions near both ends of a record are less
%     reliable (unknown Viterbi start, free end).
% Called with no inputs, it runs a small noisy example (end of this file).

%% Section 1: inputs
if nargin == 0, [r, h, sigma2, xTrue] = example_input(); end % small example at the end of this file
if nargin < 4 || isempty(Lp), Lp = 31; end
if nargin < 5 || isempty(Lq), Lq = 5; end
if nargin < 6, levels = [-0.5; -1/6; 1/6; 0.5]; end
r      = r(:);
h      = h(:);
levels = sort(levels(:));
Es     = mean(levels.^2);                            % E_s, symbol energy
Lh     = numel(h);
fixedQ = numel(Lq) > 1;                              % vector -> fixed target Q
if fixedQ
    Qfixed = Lq(:);
    Lq     = numel(Qfixed);
end
assert(Lq <= Lp + Lh - 1, 'pr_mlse: the target Q is longer than h * P (Lp + numel(h) - 1 taps).');

%% Section 2: joint design of P and Q (monic target, Delta swept)
% FFE input vector r_k = [r_k .. r_{k-Lp+1}]' = G [x_k .. x_{k-Lp-Lh+2}]' + noise,
% G(i, j) = h(j-i+1). Target taps x_k = [x_{k-Delta} .. x_{k-Delta-Lq+1}]'.
G      = toeplitz([h(1); zeros(Lp-1, 1)], [h.' zeros(1, Lp-1)]);   % Lp x (Lp+Lh-1)
Phi_rr = Es * (G * G.') + sigma2 * eye(Lp);
best   = struct('J', inf);
for Delta = 0 : Lp + Lh - 1 - Lq
    Phi_rx = Es * G(:, Delta+1 : Delta+Lq);
    B      = Es * eye(Lq) - Phi_rx.' * (Phi_rr \ Phi_rx);
    B      = (B + B.') / 2;
    if fixedQ
        Q = Qfixed;                                  % given target: only P and Delta are designed
    else
        e1 = B \ eye(Lq, 1);
        Q  = e1 / e1(1);                             % monic target, q_0 = 1
    end
    J = Q.' * B * Q;                                 % = 1 / [B^-1]_{1,1} for the monic design
    if J < best.J
        best = struct('P', Phi_rr \ (Phi_rx * Q), 'Q', Q, 'Delta', Delta, 'J', J, 'B', B);
    end
end
P = best.P;  Q = best.Q;  Delta = best.Delta;  J = best.J;

%% Section 3: FFE P
% z = R P: z_k = sum_i P(i+1) r_{k-i}, applied by FFT over the whole record (circular).
N = numel(r);
z = real(ifft(fft(r) .* fft(P, N)));                 % z_k ~ sum_j q_j x_{k-Delta-j}

%% Section 4: Viterbi on the target Q, then align by the delay
% Decision k of the Viterbi estimates x_{k-Delta}; shifting by Delta aligns xHat(k)
% with x_k (circular, like the record).
dec  = viterbi_pam(z, Q, levels);                    % level indices 1..numel(levels)
xHat = circshift(levels(dec), -Delta);
info = struct('Es', Es, 'Lp', Lp, 'Lq', Lq, 'P', P, 'Q', Q, 'Delta', Delta, 'J', J, ...
    'B', best.B, 'nStates', numel(levels)^(Lq-1), 'fixedTarget', fixedQ, ...
    'constraint', 'monic', ...
    'q', Q, 'delay', Delta, 'mse', J);               % aliases used by sim.m

%% Section 5: standalone example (no inputs): errors and plots
if nargin == 0
    fprintf('PR-MLSE example: Lp = %d, Lq = %d (%d states), delay Delta = %d\n', ...
        Lp, Lq, info.nStates, Delta);
    Binv = inv(best.B);
    fprintf('  Q = %s, J = %.3e (1/[B^-1]_11 = %.3e)\n', mat2str(Q.', 4), J, 1 / Binv(1, 1));
    fprintf('  symbol errors: %d of %d\n', nnz(xHat ~= xTrue), N);
    % Measured MSE of the FFE output against the target applied to the true
    % symbols, d = X Q (circular, like the record), compared with J = Q' B Q
    % (white symbols, white noise).
    d = real(ifft(fft(xTrue) .* fft([zeros(Delta, 1); Q], N)));
    Jmeas = mean((z - d).^2);
    fprintf('  J theory %.3e (%.2f dB below Es) | measured %.3e (%.2f dB) over %d symbols\n', ...
        J, 10*log10(Es / J), Jmeas, 10*log10(Es / Jmeas), N);

    figure;
    tiledlayout(2, 1, 'TileSpacing', 'compact');
    nexttile;
    stem(-(Lp-1)/2 : (Lp-1)/2, P, 'filled');
    grid on; box on;
    xlabel('tap index m (p_m)'); ylabel('value');
    title(sprintf('FFE P (%d taps)', Lp));
    nexttile; hold on;
    c = conv(h, P);
    target = zeros(size(c));  target(Delta+1 : Delta+Lq) = Q;
    stem(0:numel(c)-1, c, 'filled', 'DisplayName', 'h * P (achieved)');
    stem(0:numel(c)-1, target, 'DisplayName', sprintf('Q delayed by \\Delta = %d (target)', Delta));
    grid on; box on;
    xlabel('lag (symbols)'); ylabel('value');
    title('Shortened channel vs target');
    legend('Location', 'best');
end
if nargout == 0, clear xHat; end
end

%% Local functions
function dec = viterbi_pam(z, Q, levels)
% Port of eq_all_offsets.m viterbi_pam (src/mlse.py viterbi_detect_fir):
% minimize sum (z_k - sum_j q_j s_{k-j})^2. State = last Lq-1 symbols, oldest
% first (base-M digits); unknown start (all metrics 0), free end, full
% traceback. Returns level indices 1..M.
nL = numel(levels);  mem = numel(Q) - 1;  S = nL^mem;
st = (0:S-1).';
digits = mod(floor(st ./ nL.^(mem-1:-1:0)), nL);      % oldest -> newest
incoming = floor(st / nL) + (0:nL-1) * (S / nL);     % predecessors, 0-based [S x nL]
predHist = levels(digits(incoming + 1, :) + 1);       % predecessor histories
pred = Q(1) * levels(mod(st, nL) + 1) ...
     + reshape(reshape(predHist, [], mem) * flipud(Q(2:end)), S, nL);
metrics = zeros(S, 1);
choice  = zeros(S, numel(z), 'uint8');
for n = 1:numel(z)
    [m, c] = min(metrics(incoming + 1) + (z(n) - pred).^2, [], 2);
    choice(:, n) = c;
    metrics = m - min(m);
end
[~, state] = min(metrics);  state = state - 1;
dec = zeros(numel(z), 1);
for n = numel(z):-1:1
    dec(n) = mod(state, nL) + 1;
    state = floor(state / nL) + (double(choice(state + 1, n)) - 1) * (S / nL);
end
end

function [r, h, sigma2, x] = example_input()
% Small example used when pr_mlse is called with no inputs: 200 random PAM4
% symbols (fixed seed) through the 3-tap channel used by the other receiver
% examples, circular, plus white Gaussian noise with sigma = (1/6)/Q at Q = 4.
s = RandStream('mt19937ar', 'Seed', 1);
lv = [-0.5; -1/6; 1/6; 0.5];
x = lv(randi(s, 4, 200, 1));
h = [0.3; 1; 0.4];
sigma2 = ((1/6) / 4)^2;
r = real(ifft(fft(x) .* fft(h, numel(x)))) + sqrt(sigma2) * randn(s, size(x));
end
