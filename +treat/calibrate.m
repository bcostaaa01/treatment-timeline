function cal = calibrate(part, opts)
%CALIBRATE Sweep the vACC E leak reversal and report where the vACC changes state.
%   treat.calibrate()            run all three sweeps, then print the report
%   treat.calibrate('down')      one sweep only (results saved in runs/)
%   treat.calibrate('report')    print the report from saved sweeps
%
%   Sweeps (depression-like network, AMPA tau from treat.scenario):
%     'down'       start untreated at -70 mV (vACC switches itself on), lower
%                  the leak reversal step by step to -70.6 mV, no pulses.
%     'up'         start at -70.6 mV with the vACC off, raise step by step.
%     'downPulse'  like 'down', with one dlPFC pulse in the middle of each step.
%                  Shows at which value a pulse lets the dlPFC take over.
%   The two directions differ if the network has hysteresis.
%
%   opts.stepMv (default 0.05), opts.holdS (default 4), opts.pulseMs (default:
%   the scenario's pulse length). 'downPulse' results are stored per pulse
%   length, and the report lists every length that has been run.

if nargin < 1 || isempty(part)
    part = 'all';
end
if nargin < 2
    opts = struct();
end
stepMv = getOpt(opts, 'stepMv', 0.05);
holdS = getOpt(opts, 'holdS', 4);
scn = treat.scenario();
pulseMs = getOpt(opts, 'pulseMs', scn.pulseMs);

root = fileparts(fileparts(mfilename('fullpath')));
outDir = fullfile(root, 'runs');
if ~isfolder(outDir)
    mkdir(outDir);
end
elLow = -70.6;
elDown = scn.el0:-stepMv:elLow - 1e-9;
elDown = round(elDown, 4);

parts = {'down', 'up', 'downPulse'};
if strcmp(part, 'all')
    for k = 1:numel(parts)
        runPart(parts{k});
    end
    cal = report();
elseif strcmp(part, 'report')
    cal = report();
else
    runPart(part);
    cal = [];
end

    function runPart(name)
        switch name
            case 'down'
                els = elDown;
                pulses = [];
            case 'up'
                els = fliplr(elDown);
                pulses = [];
            case 'downPulse'
                els = elDown;
                pulses = ((0:numel(elDown) - 1) + 0.5) * holdS * 1000;
            otherwise
                error('treat:calibrate', 'Unknown part "%s".', name);
        end
        sched.T = numel(els) * holdS * 1000;
        sched.tau = scn.tau;
        sched.el = @(t) els(min(numel(els), floor(t / (holdS * 1000)) + 1));
        sched.pulses = pulses;
        sched.pulseMs = pulseMs;
        o = treat.runSchedule(sched, struct('seed', scn.seed));
        % Mean rate over the last second of each step.
        res.name = name;
        res.el = els;
        res.vACC = zeros(size(els));
        res.dlPFC = zeros(size(els));
        for i = 1:numel(els)
            in = o.t >= (i * holdS - 1) * 1000 & o.t < i * holdS * 1000;
            res.vACC(i) = mean(o.vACC(in));
            res.dlPFC(i) = mean(o.dlPFC(in));
        end
        res.trace = o;
        res.holdS = holdS;
        res.status = o.status;
        res.pulseMs = pulseMs;
        save(fileOf(name, pulseMs), 'res');
        fprintf('sweep %s done (%s)\n', name, o.status);
    end

    function cal = report()
        cal = struct();
        for k = 1:numel(parts)
            f = fileOf(parts{k}, scn.pulseMs);
            if ~isfile(f)
                error('treat:calibrate', 'Sweep "%s" has not been run yet.', parts{k});
            end
            s = load(f, 'res');
            cal.(parts{k}) = s.res;
        end
        highAbove = 10;   % spikes/s: above this the vACC counts as in its high state
        d = cal.down;
        u = cal.up;
        dp = cal.downPulse;
        fprintf('\nLeak reversal sweep, AMPA tau %.2f ms, seed %d, %g s per step, rates over the last second (spikes/s)\n', ...
            scn.tau, scn.seed, d.holdS);
        fprintf('%8s | %12s | %12s | %22s\n', 'E_L (mV)', 'down: vACC', 'up: vACC', ...
            sprintf('down+%d ms pulse: vACC/dlPFC', scn.pulseMs));
        for i = 1:numel(d.el)
            j = find(abs(u.el - d.el(i)) < 1e-6, 1);
            fprintf('%8.2f | %12.1f | %12.1f | %10.1f / %-10.1f\n', ...
                d.el(i), d.vACC(i), u.vACC(j), dp.vACC(i), dp.dlPFC(i));
        end
        iLeave = find(d.vACC < highAbove, 1);
        iEnter = find(u.vACC > highAbove, 1);
        if isempty(iLeave)
            cal.leaveHigh = NaN;
            fprintf('Going down without pulses the vACC never leaves its high state in this range.\n');
        else
            cal.leaveHigh = d.el(iLeave);
            fprintf('Going down without pulses the vACC leaves its high state at %.2f mV.\n', cal.leaveHigh);
        end
        if isempty(iEnter)
            cal.enterHigh = NaN;
            fprintf('Going up the vACC never switches itself on in this range.\n');
        else
            cal.enterHigh = u.el(iEnter);
            fprintf('Going up the vACC switches itself on at %.2f mV.\n', cal.enterHigh);
        end
        % Where a dlPFC pulse first takes over, for every pulse length that was run.
        files = dir(fullfile(outDir, 'calibration_downPulse_*.mat'));
        fprintf('dlPFC takes over (vACC below %d spikes/s at the end of the step) going down with one pulse per step:\n', highAbove);
        for k = 1:numel(files)
            q = load(fullfile(files(k).folder, files(k).name), 'res');
            iT = find(q.res.vACC < highAbove, 1);
            if isempty(iT)
                fprintf('  %3d ms pulse: never in this range\n', q.res.pulseMs);
            else
                fprintf('  %3d ms pulse: from %.2f mV\n', q.res.pulseMs, q.res.el(iT));
            end
            if q.res.pulseMs == scn.pulseMs
                if isempty(iT)
                    cal.takeOver = NaN;
                else
                    cal.takeOver = q.res.el(iT);
                end
            end
        end
        s10 = scn.shiftOf(10);
        s20 = scn.shiftOf(20);
        fprintf(['Chosen mapping: shiftMax %.3f mV, D50 %g mg -> 10 mg shift %.3f mV (E_L %.3f), ' ...
            '20 mg shift %.3f mV (E_L %.3f), ratio %.2f.\n'], ...
            scn.shiftMax, scn.D50, s10, scn.el0 - s10, s20, scn.el0 - s20, s20 / s10);
    end
end

function f = fileOf(name, pulseMs)
root = fileparts(fileparts(mfilename('fullpath')));
if strcmp(name, 'downPulse')
    f = fullfile(root, 'runs', sprintf('calibration_downPulse_%03d.mat', pulseMs));
else
    f = fullfile(root, 'runs', ['calibration_' name '.mat']);
end
end

function v = getOpt(opts, name, default)
if isfield(opts, name)
    v = opts.(name);
else
    v = default;
end
end
