function m = twoArea()
%TWOAREA Two-area spiking network: vACC and dlPFC, E and I leaky integrate-and-fire cells.
%   Source: Ramirez-Mahaluf, Roxin, Mayberg, Compte, Cerebral Cortex 2017
%   (PMC5939208). Table 1 (T1), Eq. 1, Eq. 3 and Methods text (MT) give the
%   values. Where the authors' Brian code (ModelDB 240954) differs from T1, the
%   code value is used (the code is the authors' own working model) and the
%   difference is named in the comment on that constant. Nothing is tuned to
%   reproduce the paper's rates.
%
%   Units: ms, mV, nS, pF. Conductances are per target cell (nS), so an
%   arriving spike adds its weight to the target's conductance, which then
%   decays. The authors' code stores the same quantity divided by the target's
%   leak conductance; the weights below are that code value times 25 nS
%   (pyramidal target) or 20 nS (interneuron target).
%
%   State columns (N-by-6):
%     1 V     membrane potential (mV)
%     2 refr  remaining refractory time (ms), > 0 means refractory
%     3 gA    AMPA conductance of the cell (nS): recurrent, inter-area, external, task
%     4 gG    GABA_A conductance of the cell (nS)
%     5 sN    NMDA gating s (Eq. 3), per excitatory cell, presynaptic
%     6 xN    NMDA transmitter x (Eq. 3), jump 1 per spike of an excitatory cell

m.name = 'twoArea';
m.N = 2000;
m.defaults = @defaultParams;
m.prepare = @prepareParams;
m.init = @initState;
m.deriv = @derivState;
m.afterStep = @afterSpike;
m.preStep = @poissonInput;
m.observables = @(s) struct('V', s(:, 1));
m.signals = @signals;
m.integrator = 'euler';
m.dt = 0.1;     % ms, the paper's time step (MT, spiking network model)
m.dtMax = 0.1;  % ms
m.groups = struct( ...
    'name', {'vACC E', 'vACC I', 'dlPFC E', 'dlPFC I'}, ...
    'area', {'vACC', 'vACC', 'dlPFC', 'dlPFC'}, ...
    'idx', {1:800, 801:1000, 1001:1800, 1801:2000});
m.areaNames = {'vACC', 'dlPFC'};

m.paramInfo = struct( ...
    'name', {'tauAMPA_vACC', 'VL_vACC_E'}, ...
    'label', {'Glutamate decay, vACC AMPA tau (ms)', ...
              '5-HT1A-type excitability shift (vACC E leak reversal, mV)'}, ...
    'min', {2, -70.6}, ...
    'max', {2.15, -70});
m.inputInfo = struct('label', 'none (external drive is inside the model)', ...
    'unit', '', 'min', 0, 'max', 0, 'default', 0);
end

function p = defaultParams()
% Single-cell parameters (T1 and code agree).
p.gm = [25 20];          % nS, leak conductance, pyramidal and interneuron (T1; code tauE = 20 ms, tauI = 10 ms)
p.Cm = [500 200];        % pF (T1: 0.5 nF, 0.2 nF; code cmE, cmI)
p.tref = [2 1];         % ms, refractory period (T1; code refE, refI)
% Synaptic conductances, nS. Column 1 = target pyramidal, column 2 = target interneuron.
% Each entry gives the code value (weight x target leak conductance) and the T1 value.
p.wExt = [0.082708 * 25, 0.081 * 20];        % code: 2.0677, 1.62. T1: 0.21, 0.16 (silent network)
p.wAmpaRec = [0.0009454 * 25, 0.0004 * 20];  % code: 0.02364, 0.008. T1: 0.024, 0.008
p.wAmpaInter = [0, 0.0004 * 20];             % inter-area AMPA onto interneurons, code 0.008. T1: 0.1
p.wNmda = [0.001761 * 25, 0.0012 * 20];      % code: 0.044025, 0.024. T1: 0.044, 0.024
p.wGaba = [0.005 * 25, 0.004865 * 20];       % code: 0.125 (onto E), 0.0973 (onto I). T1: 0.1, 0.097
p.wTask = 0.0955 * 25;                       % nS, task AMPA onto pyramidal cells, code: 2.3875. MT and Fig. 2 legend: 2.4
% Membrane and spike rule (Eq. 1 and MT; code Vt, Vr, Elv, El).
p.VL = -70;              % mV, leak reversal for dlPFC and all interneurons (MT, code El)
p.Vth = -50;             % mV (MT; code Vt)
p.Vres = -55;            % mV (MT; code Vr)
% Reversal potentials and time constants.
p.Vsyn_E = 0;            % mV, AMPA and NMDA (MT)
p.Vsyn_I = -70;          % mV, GABA_A (MT; code -gi*(V+70 mV))
p.tauAMPA = 2;           % ms, AMPA decay, dlPFC (MT; code tauad)
p.tauGABA = 10;          % ms, GABA_A decay (MT; code taug)
p.tauNMDA = 100;         % ms, NMDA decay (Eq. 3; code taun)
p.tauX = 2;              % ms, NMDA rise (Eq. 3; code taux)
p.alphaS = 0.5;          % 1/ms, NMDA saturation (Eq. 3; code alpha = 0.5 kHz)
p.Ven = 16.129;          % mV, NMDA Mg block: 1/(1 + exp(-V/Ven)/3.57) (code Ven); MT gives 0.062 per mV
% External drive (MT; code extinput*, taskinput*).
p.vExt = 1800;           % Hz, Poisson rate per neuron, both cell types, both areas
p.taskRate = 200;        % Hz, task Poisson rate on target pyramidal cells (Fig. 2 legend; code 200 Hz)
% Control 1: glutamate decay in vACC (MT, MDD model; code tauav). Healthy = 2 ms.
p.tauAMPA_vACC = 2;      % ms; 2.05, 2.1, 2.15 ms in the MDD model
% Control 2: SSRI-like shift of vACC excitatory leak reversal (MT; code Elv). Healthy = -70 mV.
p.VL_vACC_E = -70;       % mV; -70.6 mV for the maximal SSRI dose
% Task pulses are switched on per step by runTwoArea (or a live view) via p.stimOn.
p.stimOn = [0 0];        % [vACC, dlPFC]
end

function p = prepareParams(params, seed)
%PREPAREPARAMS Add per-cell vectors and the seeded random stream.
%   The paper's connectivity is all-to-all (code S = 1, connect_random with
%   p = 1, self-connections included), so no connectivity is drawn. The seed
%   drives only the Poisson inputs, through p.stream.
p = params;
p.seed = seed;
p.stream = RandStream('mt19937ar', 'Seed', seed);
N = 2000;
isE = false(N, 1);
isV = false(N, 1);
isV(1:1000) = true;
isE([1:800, 1001:1800]) = true;
p.isE = isE;
p.isV = isV;
p.ix.vE = find(isV & isE);
p.ix.vI = find(isV & ~isE);
p.ix.dE = find(~isV & isE);
p.ix.dI = find(~isV & ~isE);
toE = double(isE);
p.gmv = p.gm(1) * toE + p.gm(2) * (1 - toE);
p.Cmv = p.Cm(1) * toE + p.Cm(2) * (1 - toE);
p.trefv = p.tref(1) * toE + p.tref(2) * (1 - toE);
p.wExtv = p.wExt(1) * toE + p.wExt(2) * (1 - toE);
p.wAmpaOwn = p.wAmpaRec(1) * toE + p.wAmpaRec(2) * (1 - toE);
p.wAmpaOther = p.wAmpaInter(1) * toE + p.wAmpaInter(2) * (1 - toE);
p.wNmdav = p.wNmda(1) * toE + p.wNmda(2) * (1 - toE);
p.wGabav = p.wGaba(1) * toE + p.wGaba(2) * (1 - toE);
end

function [tauA, VLv] = perCell(p)
% Control-dependent per-cell values, computed on each call so that control
% changes between steps take effect without calling prepare again.
N = numel(p.isE);
tauA = p.tauAMPA * ones(N, 1);
tauA(p.isV) = p.tauAMPA_vACC;   % AMPA received by vACC cells (E and I), incl. external and task
VLv = p.VL * ones(N, 1);
VLv(p.ix.vE) = p.VL_vACC_E;     % SSRI-like shift of vACC excitatory leak reversal
end

function s = initState(p, N)
s = zeros(N, 6);
[~, VLv] = perCell(p);
s(:, 1) = VLv;
end

function d = derivState(~, s, ~, p)
[tauA, VLv] = perCell(p);
V = s(:, 1);
refr = s(:, 2);
gA = s(:, 3);
gG = s(:, 4);
sN = s(:, 5);
xN = s(:, 6);
N = size(s, 1);

% NMDA input: gen_i = wNmda_i * sum of sN over excitatory cells of the same area (code E_gen, I_gen).
SNv = sum(sN(p.ix.vE));
SNd = sum(sN(p.ix.dE));
SNown = zeros(N, 1);
SNown(p.isV) = SNv;
SNown(~p.isV) = SNd;
gNmda = p.wNmdav .* SNown;
block = 1 ./ (1 + exp(-V / p.Ven) / 3.57);   % Mg block, MT: 1 / (1 + [Mg] exp(-0.062 V) / 3.57)

% Conductance form I = g (V - V_syn) (MT, after Eq. 2). AMPA and NMDA reverse at 0 mV.
Isyn = (gA + gNmda .* block) .* (V - p.Vsyn_E) + gG .* (V - p.Vsyn_I);

% Eq. 1: C_m dV/dt = -g_m (V - V_L) - I_syn. Units nS, pF, mV, ms give mV/ms.
dV = (-p.gmv .* (V - VLv) - Isyn) ./ p.Cmv;
inRef = refr > 0;
dV(inRef) = 0;  % held at the reset potential during the refractory period

d = zeros(N, 6);
d(:, 1) = dV;
d(:, 2) = -double(inRef);
d(:, 3) = -gA ./ tauA;        % per receiving cell, as in the code (gea decays with tauav or tauad)
d(:, 4) = -gG / p.tauGABA;
% Eq. 3: ds/dt = -s / tau_NMDA + alpha_s x (1 - s); dx/dt = -x / tau_x.
d(:, 5) = -sN / p.tauNMDA + p.alphaS * xN .* (1 - sN);
d(:, 6) = -xN / p.tauX;
end

function [s, spiked] = afterSpike(s, p)
% Spike when V crosses V_th outside the refractory period; reset, jumps (Eq. 3, MT).
spiked = s(:, 1) >= p.Vth & s(:, 2) <= 0;
s(spiked, 1) = p.Vres;
s(spiked, 2) = p.trefv(spiked);
spE = spiked & p.isE;
spI = spiked & ~p.isE;
s(spE, 6) = s(spE, 6) + 1;   % NMDA transmitter jump of 1 per excitatory spike
% Counts per source group, then each target receives its weight times the count.
nEv = sum(spE & p.isV);
nEd = sum(spE & ~p.isV);
nIv = sum(spI & p.isV);
nId = sum(spI & ~p.isV);
ownE = zeros(numel(spiked), 1);
ownE(p.isV) = nEv;
ownE(~p.isV) = nEd;
otherE = zeros(numel(spiked), 1);
otherE(p.isV) = nEd;
otherE(~p.isV) = nEv;
ownI = zeros(numel(spiked), 1);
ownI(p.isV) = nIv;
ownI(~p.isV) = nId;
s(:, 3) = s(:, 3) + p.wAmpaOwn .* ownE + p.wAmpaOther .* otherE;
s(:, 4) = s(:, 4) + p.wGabav .* ownI;
end

function s = poissonInput(s, p, dt)
% External Poisson AMPA input and task pulses, Bernoulli per step (Poisson in the
% small-probability limit). Each arrival adds the weight to the cell's AMPA conductance.
N = size(s, 1);
arrive = rand(p.stream, N, 1) < p.vExt * dt * 1e-3;
s(arrive, 3) = s(arrive, 3) + p.wExtv(arrive);
if p.stimOn(1)
    idx = p.ix.vE;
    hit = rand(p.stream, numel(idx), 1) < p.taskRate * dt * 1e-3;
    s(idx(hit), 3) = s(idx(hit), 3) + p.wTask;
end
if p.stimOn(2)
    idx = p.ix.dE;
    hit = rand(p.stream, numel(idx), 1) < p.taskRate * dt * 1e-3;
    s(idx(hit), 3) = s(idx(hit), 3) + p.wTask;
end
end

function out = signals(state, p)
%SIGNALS Field-potential proxy, our own choice (the paper does not define one).
%   Per area: sum over excitatory cells of |I_AMPA| + |I_NMDA| + |I_GABA|, in pA
%   (Mazzoni et al. 2008 style proxy). The paper's spectra were multitaper
%   (Chronux, 5 tapers, 1 s windows, activated states); we use Welch.
V = state(:, 1);
SNv = sum(state(p.ix.vE, 5));
SNd = sum(state(p.ix.dE, 5));
SNown = zeros(size(V));
SNown(p.isV) = SNv;
SNown(~p.isV) = SNd;
gNmda = p.wNmdav .* SNown;
block = 1 ./ (1 + exp(-V / p.Ven) / 3.57);
cur = abs(state(:, 3) .* V) + abs(gNmda .* block .* V) + abs(state(:, 4) .* (V - p.Vsyn_I));
out.lfp = [sum(cur(p.ix.vE)), sum(cur(p.ix.dE))];
out.lfpDefined = true;
out.lfpLabel = 'own proxy, sum of |AMPA|+|NMDA|+|GABA| currents on E cells (not defined by the paper)';
out.areaNames = {'vACC', 'dlPFC'};
end
