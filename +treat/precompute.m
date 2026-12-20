function precompute(part)
%PRECOMPUTE Run the treatment scenario once without graphics and store it for replay.
%   treat.precompute()             both columns, then merge (about 14 minutes)
%   treat.precompute('healthy')    one column only (to run the two in parallel)
%   treat.precompute('depressed')
%   treat.precompute('merge')      combine the two column files
%
%   The result, runs/scenario_replay.mat, holds the spike count of every cell
%   in 5 ms bins for both columns. app.depressionView replays it, so the
%   timeline can be scrubbed and played at any speed. The file is only valid
%   for the parameters in treat.scenario it was computed with.
%   The network model is models.twoArea, unchanged, stepped exactly as in the app.

if nargin < 1
    part = 'all';
end
scn = treat.scenario();
root = fileparts(fileparts(mfilename('fullpath')));
outDir = fullfile(root, 'runs');
if ~isfolder(outDir)
    mkdir(outDir);
end
binMs = 5;

switch part
    case 'all'
        runColumn(1);
        runColumn(2);
        mergeColumns();
    case 'healthy'
        runColumn(1);
    case 'depressed'
        runColumn(2);
    case 'merge'
        mergeColumns();
    otherwise
        error('treat:precompute', 'Unknown part "%s".', part);
end

    function runColumn(c)
        m = models.twoArea();
        dt = m.dt;
        p = m.prepare(m.defaults(), scn.seed);
        state = m.init(p, m.N);
        if c == 2
            p.tauAMPA_vACC = scn.tau;
            p.VL_vACC_E = scn.el0;
        end
        binSteps = round(binMs / dt);
        nBins = round(scn.totalS * 1000 / binMs);
        col.cnt = zeros(m.N, nBins, 'uint8');
        col.el = repmat(scn.el0, 1, nBins);
        col.pulses = zeros(1, 0);
        col.status = 'ok';
        nextPulse = scn.pulseEveryS * 1000;
        pulseEnd = -Inf;
        t0 = tic;
        for b = 1:nBins
            acc = zeros(m.N, 1);
            for s = 1:binSteps
                t = ((b - 1) * binSteps + s - 1) * dt;
                if c == 2
                    p.VL_vACC_E = scn.el(t / 1000);
                end
                if t >= nextPulse
                    pulseEnd = t + scn.pulseMs;
                    col.pulses(end + 1) = t;
                    nextPulse = nextPulse + scn.pulseEveryS * 1000;
                end
                % Task pulses go to the dlPFC in both columns, as in the app.
                p.stimOn = [0, double(t < pulseEnd)];
                [state, spiked] = sim.step(m, state, 0, p, t, dt);
                acc = acc + spiked;
            end
            col.cnt(:, b) = uint8(acc);
            if c == 2
                col.el(b) = p.VL_vACC_E;
            end
            if ~sim.checkState(state)
                col.status = 'diverged';
                col.cnt = col.cnt(:, 1:b);
                col.el = col.el(1:b);
                break
            end
            if mod(b, round(5000 / binMs)) == 0
                fprintf('column %d: %g of %g s simulated, %.0f s elapsed\n', ...
                    c, b * binMs / 1000, scn.totalS, toc(t0));
            end
        end
        save(colFile(c), 'col', '-v7.3');
        fprintf('column %d done (%s)\n', c, col.status);
    end

    function mergeColumns()
        rep.cnt = cell(1, 2);
        for c = 1:2
            if ~isfile(colFile(c))
                error('treat:precompute', 'Column %d has not been computed yet.', c);
            end
            q = load(colFile(c), 'col');
            if ~strcmp(q.col.status, 'ok')
                error('treat:precompute', 'Column %d did not finish: %s.', c, q.col.status);
            end
            rep.cnt{c} = q.col.cnt;
            if c == 2
                rep.el = q.col.el;
                rep.pulses = q.col.pulses;
            end
        end
        rep.binMs = binMs;
        rep.sig = treat.signature(scn);
        save(fullfile(outDir, 'scenario_replay.mat'), 'rep', '-v7.3');
        fprintf('replay file written: runs/scenario_replay.mat\n');
    end

    function f = colFile(c)
        names = {'healthy', 'depressed'};
        f = fullfile(outDir, ['replay_' names{c} '.mat']);
    end
end
