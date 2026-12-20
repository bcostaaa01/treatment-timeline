function fig = depressionView()
%DEPRESSIONVIEW Healthy and depression-like two-area networks side by side.
%   fig = app.depressionView()
%
%   Both columns run models.twoArea with the same seed. The left column stays
%   at the model defaults. The right column takes its controls from
%   m.paramInfo and starts with the glutamate decay control at its maximum.
%   Both columns advance in the same steps (interleaved inside each tick), so
%   they always show the same simulated time. The pulse buttons switch the
%   task input on in both columns at once.
%
%   Brain maps: the 12 highlighted atlas regions stand for the two model areas,
%   on both sides. vACC = Area_25, Area_s32. dlPFC = Area_46, Area_9-46d,
%   Area_anterior_9-46v, Area_posterior_9-46v. The other regions are not
%   simulated and are drawn in grey.

seed = 1;
tickPeriod = 0.02;    % timer period, real s
drawEvery = 3;        % redraw every nth tick: drawing costs more than stepping
budget = 0.1;         % real s of stepping per tick, both columns together
fadeMs = 30;          % a firing cell fades back over this much simulated time
smoothMs = 50;        % rate smoothing window, simulated ms
traceMs = 2000;       % traces show this much simulated time
pulseMs = 250;        % task pulse length, as in validation/validate_two_area.m
rateMax = 40;         % shared colour scale of the brain maps, spikes/s
traceYMax = 100;      % shared y axis of the traces, spikes/s
rateLimit = 200;      % spikes/s per cell in any group: pause both columns
colNames = {'Healthy', 'Depression-like'};
areaCol = [0.85 0.40 0.12; 0.13 0.42 0.62];   % vACC, dlPFC
restCol = [0.89 0.90 0.91];
mapGrey = [0.72 0.73 0.75];
mapEdge = [0.45 0.46 0.48];
rateMap = interp1(linspace(0, 1, 4), [0.97 0.97 0.96; 0.99 0.85 0.55; ...
    0.90 0.40 0.20; 0.45 0.08 0.15], linspace(0, 1, 256));
caption = ['Reproduces one published hypothesis (Ramirez-Mahaluf et al. 2017): ' ...
    'slower glutamate clearance keeps the vACC overactive. ' ...
    'Not a model of serotonin levels and not clinical evidence.'];

m = models.twoArea();
N = m.N;
dt = m.dt;
info = m.paramInfo;
groups = m.groups;
G = numel(groups);
groupIdx = {groups.idx};
groupSize = cellfun(@numel, groupIdx);
areaNames = cellstr(m.areaNames);
A = numel(areaNames);
capRate = round((traceMs + smoothMs) / dt);
traceSteps = round(traceMs / dt);
smoothSteps = round(smoothMs / dt);

% Each area has one excitatory and one inhibitory group.
areaOfGroup = zeros(1, G);
isInh = false(1, G);
for g = 1:G
    areaOfGroup(g) = find(strcmp(areaNames, char(groups(g).area)), 1);
    isInh(g) = endsWith(groups(g).name, 'I');
end
eGroup = zeros(1, A);
iGroup = zeros(1, A);
unitGroup = zeros(N, 1);
for g = 1:G
    unitGroup(groupIdx{g}) = g;
end
for a = 1:A
    eGroup(a) = find(areaOfGroup == a & ~isInh, 1);
    iGroup(a) = find(areaOfGroup == a & isInh, 1);
end

% Dot grid per area: excitatory block on the left, inhibitory block on the right.
nE = groupSize(eGroup(1));
nI = groupSize(iGroup(1));
eCols = 40;
gridRows = nE / eCols;
iCols = nI / gridRows;
kE = (0:nE - 1)';
kI = (0:nI - 1)';
posAll = [mod(kE, eCols), gridRows - 1 - floor(kE / eCols); ...
    eCols + 1 + mod(kI, iCols), gridRows - 1 - floor(kI / iCols)];
cellsA = cell(1, A);
litRGB = cell(1, A);
restRGB = repmat(restCol, nE + nI, 1);
isIcell = [false(nE, 1); true(nI, 1)];
for a = 1:A
    cellsA{a} = [groupIdx{eGroup(a)}(:); groupIdx{iGroup(a)}(:)];
    litRGB{a} = (~isIcell) .* areaCol(a, :) + isIcell .* (0.45 * areaCol(a, :));
end

% Atlas regions that stand for the model areas.
atlas = brain.fetchAtlas();
nR = numel(atlas.name);
hiBase = {{'Area_25', 'Area_s32'}, ...
    {'Area_46', 'Area_9-46d', 'Area_anterior_9-46v', 'Area_posterior_9-46v'}};
regionArea = zeros(nR, 1);
for a = 1:A
    for b = 1:numel(hiBase{a})
        base = hiBase{a}{b};
        regionArea(atlas.name == base + "_L" | atlas.name == base + "_R") = a;
    end
end
hi = find(regionArea > 0);
nHi = numel(hi);
nNotSim = nR - nHi;
mapNote = sprintf(['Highlighted (both sides): vACC = Area_25, Area_s32; ' ...
    'dlPFC = Area_46, Area_9-46d, Area_anterior_9-46v, Area_posterior_9-46v. ' ...
    '%d of %d regions are not simulated.'], nNotSim, nR);

% Initial control values. The right column starts at the depression-like
% setting: glutamate decay at its maximum, everything else at the default.
defaults = m.defaults();
initVal = zeros(1, numel(info));
for i = 1:numel(info)
    initVal(i) = defaults.(info(i).name);
end
iTau = find(strcmp({info.name}, 'tauAMPA_vACC'), 1);
if ~isempty(iTau)
    initVal(iTau) = info(iTau).max;
end

defaultLines = {'Fixed model defaults in this column:'};
for i = 1:numel(info)
    defaultLines{end + 1} = sprintf('%s: %s', info(i).label, fmt(defaults.(info(i).name))); %#ok<AGROW>
end
defaultLines{end + 1} = sprintf('seed: %d', seed);

% Shared run state. Both columns share stepCount, so they always match in time.
C = repmat(struct('params', [], 'state', [], 'lastSpk', [], 'cnt', []), 1, 2);
H = struct();
stepCount = 0;
pulseEnd = -Inf(1, A);   % simulated ms at which each area's pulse ends
paused = false;
failed = false;
speedEMA = NaN;
lastTickT = tic;
prevDone = 0;
tickN = 0;
tmr = [];

fig = uifigure('Name', 'Two-area network: healthy vs depression-like', ...
    'Color', [1 1 1], 'Position', [40 40 1500 1000]);
fig.DeleteFcn = @(~, ~) stopAndDeleteTimer();
root = uigridlayout(fig, [4 1], 'RowHeight', {30, '1x', 44, 20}, ...
    'Padding', [16 14 16 12], 'RowSpacing', 10, 'BackgroundColor', [1 1 1]);

hdr = uigridlayout(root, [1 4], 'ColumnWidth', {'1x', 170, 170, 340}, ...
    'Padding', 0, 'ColumnSpacing', 10, 'BackgroundColor', [1 1 1]);
hdr.Layout.Row = 1;
uilabel(hdr, 'Text', 'Two-area spiking network: healthy vs depression-like', ...
    'FontSize', 18, 'FontWeight', 'bold');
pulseBtn = gobjects(1, A);
for a = 1:A
    pulseBtn(a) = uibutton(hdr, 'Text', sprintf('Pulse %s', areaNames{a}), ...
        'ButtonPushedFcn', @(~, ~) pulse(a));
    pulseBtn(a).Layout.Column = a + 1;
end
speedLbl = uilabel(hdr, 'Text', 'Simulated ms per real second: measuring', ...
    'HorizontalAlignment', 'right', 'FontSize', 12);
speedLbl.Layout.Column = 4;

main = uigridlayout(root, [5 2], 'RowHeight', {26, 240, 220, 190, 120}, ...
    'ColumnWidth', {'1x', '1x'}, 'Padding', 0, 'RowSpacing', 12, ...
    'ColumnSpacing', 28, 'BackgroundColor', [1 1 1]);
main.Layout.Row = 2;

pauseBtn = [];
resetBtn = [];
sld = cell(1, numel(info));
ro = cell(1, numel(info));
colTitle = cell(1, 2);

for c = 1:2
    colTitle{c} = uilabel(main, 'Text', colNames{c}, 'FontSize', 15, 'FontWeight', 'bold');
    colTitle{c}.Layout.Row = 1;
    colTitle{c}.Layout.Column = c;

    % Brain maps: top view and side view, mapping note underneath.
    mg = uigridlayout(main, [2 2], 'RowHeight', {'1x', 36}, 'ColumnWidth', {'1x', '1x'}, ...
        'Padding', 0, 'RowSpacing', 2, 'ColumnSpacing', 10, 'BackgroundColor', [1 1 1]);
    mg.Layout.Row = 2;
    mg.Layout.Column = c;
    H(c).axTop = uiaxes(mg);
    H(c).axTop.Layout.Row = 1;
    H(c).axTop.Layout.Column = 1;
    H(c).axSide = uiaxes(mg);
    H(c).axSide.Layout.Row = 1;
    H(c).axSide.Layout.Column = 2;
    note = uilabel(mg, 'Text', mapNote, 'FontSize', 10, 'WordWrap', 'on', ...
        'FontColor', [0.35 0.35 0.35], 'VerticalAlignment', 'top');
    note.Layout.Row = 2;
    note.Layout.Column = [1 2];

    % Neuron panels, one per area.
    ng = uigridlayout(main, [1 A], 'ColumnWidth', repmat({'1x'}, 1, A), ...
        'Padding', 0, 'ColumnSpacing', 12, 'BackgroundColor', [1 1 1]);
    ng.Layout.Row = 3;
    ng.Layout.Column = c;
    for a = 1:A
        H(c).axN(a) = uiaxes(ng);
        H(c).axN(a).Layout.Column = a;
    end

    % Traces.
    H(c).axT = uiaxes(main);
    H(c).axT.Layout.Row = 4;
    H(c).axT.Layout.Column = c;

    % Controls row: defaults (left) or buttons and sliders (right).
    if c == 1
        tb = uitextarea(main, 'Editable', 'off', 'Value', defaultLines, 'FontSize', 11);
        tb.Layout.Row = 5;
        tb.Layout.Column = 1;
    else
        ctrlG = uigridlayout(main, [2 2], 'RowHeight', {34, 76}, ...
            'ColumnWidth', {'1x', '1x'}, 'Padding', 0, 'RowSpacing', 8, ...
            'ColumnSpacing', 16, 'BackgroundColor', [1 1 1]);
        ctrlG.Layout.Row = 5;
        ctrlG.Layout.Column = 2;
        btnG = uigridlayout(ctrlG, [1 2], 'ColumnWidth', {'1x', '1x'}, ...
            'Padding', 0, 'ColumnSpacing', 8, 'BackgroundColor', [1 1 1]);
        btnG.Layout.Row = 1;
        btnG.Layout.Column = [1 2];
        pauseBtn = uibutton(btnG, 'Text', 'Pause', ...
            'ButtonPushedFcn', @(~, ~) togglePause());
        pauseBtn.Layout.Column = 1;
        resetBtn = uibutton(btnG, 'Text', 'Reset', ...
            'ButtonPushedFcn', @(~, ~) startRun());
        resetBtn.Layout.Column = 2;
        for i = 1:numel(info)
            [sld{i}, ro{i}] = sliderBlock(ctrlG, i, info(i).label, ...
                [info(i).min info(i).max], initVal(i));
            readout = ro{i};
            idx = i;
            sld{i}.ValueChangingFcn = @(~, e) set(readout, 'Text', fmt(e.Value));
            sld{i}.ValueChangedFcn = @(s, ~) setParam(idx, s.Value);
        end
    end
end

msgArea = uitextarea(root, 'Editable', 'off', 'Value', {'Starting.'}, 'FontSize', 11);
msgArea.Layout.Row = 3;
capLbl = uilabel(root, 'Text', caption, 'FontSize', 11, ...
    'FontColor', [0.35 0.35 0.35]);
capLbl.Layout.Row = 4;

% Static parts of the figure: atlas maps, neuron panels, trace axes.
hiX = atlas.xyz(hi, 1);
hiY = atlas.xyz(hi, 2);
hiZ = atlas.xyz(hi, 3);
for c = 1:2
    ax = H(c).axTop;
    hold(ax, 'on');
    scatter(ax, atlas.xyz(:, 1), atlas.xyz(:, 2), 26, mapGrey, 'filled', ...
        'MarkerEdgeColor', mapEdge, 'LineWidth', 0.5, 'PickableParts', 'none');
    H(c).hiTop = scatter(ax, hiX, hiY, 70, zeros(nHi, 1), 'filled', ...
        'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.6, 'PickableParts', 'none');
    styleMap(ax, 'Top view (front up)');
    ax.XLim = [min(atlas.xyz(:, 1)) - 6, max(atlas.xyz(:, 1)) + 6];
    ax.YLim = [min(atlas.xyz(:, 2)) - 6, max(atlas.xyz(:, 2)) + 6];

    ax = H(c).axSide;
    hold(ax, 'on');
    scatter(ax, atlas.xyz(:, 2), atlas.xyz(:, 3), 26, mapGrey, 'filled', ...
        'MarkerEdgeColor', mapEdge, 'LineWidth', 0.5, 'PickableParts', 'none');
    H(c).hiSide = scatter(ax, hiY, hiZ, 70, zeros(nHi, 1), 'filled', ...
        'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.6, 'PickableParts', 'none');
    styleMap(ax, 'Side view (front right)');
    ax.XLim = [min(atlas.xyz(:, 2)) - 6, max(atlas.xyz(:, 2)) + 6];
    ax.YLim = [min(atlas.xyz(:, 3)) - 6, max(atlas.xyz(:, 3)) + 6];
    for a = 1:A
        rr = hi(regionArea(hi) == a & atlas.xyz(hi, 1) > 0);
        cx = mean(atlas.xyz(rr, :), 1);
        text(H(c).axTop, cx(1) + 9, cx(2), areaNames{a}, 'FontWeight', 'bold', ...
            'FontSize', 11, 'Color', [0.2 0.2 0.2]);
        text(H(c).axSide, cx(2) + 6, cx(3) + 7, areaNames{a}, 'FontWeight', 'bold', ...
            'FontSize', 11, 'Color', [0.2 0.2 0.2]);
    end
    colormap(H(c).axTop, rateMap);
    colormap(H(c).axSide, rateMap);
    H(c).axTop.CLim = [0 rateMax];
    H(c).axSide.CLim = [0 rateMax];
    cb = colorbar(H(c).axSide);
    cb.Label.String = 'excitatory spikes/s';
    cb.Ticks = 0:10:rateMax;

    for a = 1:A
        ax = H(c).axN(a);
        axis(ax, 'off');
        ax.XLim = [-1, eCols + iCols + 2];
        ax.YLim = [-1, gridRows];
        H(c).scN(a) = scatter(ax, posAll(:, 1), posAll(:, 2), 24, restRGB, 'filled', ...
            'PickableParts', 'none');
        hE = line(ax, NaN, NaN, 'LineStyle', 'none', 'Marker', 'o', ...
            'MarkerSize', 6, 'MarkerFaceColor', areaCol(a, :), 'MarkerEdgeColor', 'none');
        hI = line(ax, NaN, NaN, 'LineStyle', 'none', 'Marker', 'o', ...
            'MarkerSize', 6, 'MarkerFaceColor', 0.45 * areaCol(a, :), 'MarkerEdgeColor', 'none');
        lg = legend(ax, [hE hI], {sprintf('excitatory (%d)', nE), ...
            sprintf('inhibitory (%d)', nI)}, 'Location', 'southoutside', ...
            'Orientation', 'horizontal', 'Box', 'off');
        lg.FontSize = 10;
        lg.AutoUpdate = 'off';
        title(ax, sprintf('%s, %d cells', areaNames{a}, nE + nI), 'FontSize', 12);
    end

    ax = H(c).axT;
    ax.Box = 'off';
    ax.YLim = [0 traceYMax];
    ax.XLim = [0 traceMs / 1000];
    ylabel(ax, 'spikes/s per cell');
    xlabel(ax, 'simulated time (s)');
    title(ax, sprintf('Excitatory rate, last %g s (%d ms smoothing)', traceMs / 1000, smoothMs), ...
        'FontSize', 12);
    for a = 1:A
        H(c).lineT(a) = line(ax, NaN, NaN, 'Color', areaCol(a, :), 'LineWidth', 1.8, ...
            'PickableParts', 'none');
    end
    lg = legend(ax, H(c).lineT, areaNames, 'Location', 'northeast', 'Box', 'off');
    lg.FontSize = 10;
    lg.AutoUpdate = 'off';
end

for c = 1:2
    for ax = [H(c).axTop, H(c).axSide, H(c).axN, H(c).axT]
        disableDefaultInteractivity(ax);
        ax.Toolbar.Visible = 'off';
    end
end

tmr = timer('Name', 'depression-view', 'Tag', 'app.depressionView', ...
    'ExecutionMode', 'fixedSpacing', 'Period', tickPeriod, ...
    'BusyMode', 'drop', 'TimerFcn', @(~, ~) onTick());
startRun();

    function startRun()
        stopTimer();
        for c = 1:2
            C(c).params = m.prepare(m.defaults(), seed);
            C(c).state = m.init(C(c).params, N);
            C(c).lastSpk = -Inf(N, 1);
            C(c).cnt = zeros(G, capRate);
        end
        for i = 1:numel(info)
            C(2).params.(info(i).name) = sld{i}.Value;
        end
        stepCount = 0;
        pulseEnd = -Inf(1, A);
        failed = false;
        paused = false;
        speedEMA = NaN;
        prevDone = 0;
        pauseBtn.Text = 'Pause';
        pauseBtn.Enable = 'on';
        setPulseEnabled(true);
        for c = 1:2
            for a = 1:A
                H(c).lineT(a).XData = NaN;
                H(c).lineT(a).YData = NaN;
            end
        end
        speedLbl.Text = 'Simulated ms per real second: measuring';
        showMsg({'Running.'});
        redraw();
        startTimer();
    end

    function pulse(a)
        if failed
            return;
        end
        pulseEnd(a) = stepCount * dt + pulseMs;
        showMsg({sprintf('%s task pulse: %d ms in both columns.', areaNames{a}, pulseMs)});
    end

    function setPulseEnabled(on)
        for a = 1:A
            if on
                pulseBtn(a).Enable = 'on';
            else
                pulseBtn(a).Enable = 'off';
            end
        end
    end

    function onTick()
        if ~isvalid(fig) || paused || failed
            return;
        end
        try
            % Speed is measured between tick starts, so it includes the wait
            % between ticks and matches what the user sees.
            elapsed = toc(lastTickT);
            lastTickT = tic;
            if prevDone > 0 && elapsed > 0
                inst = prevDone * dt / elapsed;
                if isnan(speedEMA)
                    speedEMA = inst;
                else
                    speedEMA = 0.7 * speedEMA + 0.3 * inst;
                end
            end
            prevDone = runBatch();
            tickN = tickN + 1;
            if mod(tickN, drawEvery) == 0
                redraw();
            end
            updateSpeed();
            checkRates();
        catch err
            stopTimer();
            paused = true;
            pauseBtn.Text = 'Resume';
            showMsg({'Stopped by an error:', err.message});
        end
    end

    function nDone = runBatch()
        nDone = 0;
        tb = tic;
        while toc(tb) < budget
            k = stepCount + nDone;
            tNow = k * dt;
            stim = double(tNow < pulseEnd);
            newS = cell(1, 2);
            spk = cell(1, 2);
            for c = 1:2
                pc = C(c).params;
                pc.stimOn = stim;
                [newS{c}, spk{c}] = sim.step(m, C(c).state, 0, pc, tNow, dt);
            end
            ok = cellfun(@sim.checkState, newS);
            if ~all(ok)
                failSim(~ok, tNow + dt);
                break;
            end
            for c = 1:2
                C(c).state = newS{c};
                C(c).lastSpk(spk{c}) = tNow;
                C(c).cnt(:, mod(k, capRate) + 1) = accumarray(unitGroup, double(spk{c}), [G 1]);
            end
            nDone = nDone + 1;
        end
        stepCount = stepCount + nDone;
    end

    function updateSpeed()
        if isnan(speedEMA)
            speedLbl.Text = 'Simulated ms per real second: measuring';
        else
            speedLbl.Text = sprintf('Simulated ms per real second: %.1f', speedEMA);
        end
    end

    function checkRates()
        if failed || stepCount < smoothSteps
            return;
        end
        over = false(1, 2);
        for c = 1:2
            rG = groupRates(c);
            over(c) = any(rG > rateLimit);
        end
        if any(over)
            pauseRun(over);
        end
    end

    function rG = groupRates(c)
        % Spikes/s per cell for each group over the smoothing window.
        k = stepCount - smoothSteps:stepCount - 1;
        rG = sum(C(c).cnt(:, mod(k, capRate) + 1), 2)' ./ ...
            (groupSize * smoothMs * 1e-3);
    end

    function rA = areaRates(c)
        % Excitatory spikes/s per cell per area over the smoothing window.
        rG = groupRates(c);
        rA = rG(eGroup);
    end

    function redraw()
        tNow = stepCount * dt;
        if stepCount > 0
            for c = 1:2
                rA = areaRates(c);
                H(c).hiTop.CData = rA(regionArea(hi))';
                H(c).hiSide.CData = rA(regionArea(hi))';
                for a = 1:A
                    last = C(c).lastSpk(cellsA{a});
                    w = max(0, 1 - (tNow - last) / fadeMs);
                    H(c).scN(a).CData = restRGB + w .* (litRGB{a} - restRGB);
                end
                nT = min(stepCount, capRate);
                k = stepCount - nT:stepCount - 1;
                idx = mod(k, capRate) + 1;
                nShow = min(nT, traceSteps);
                tS = (k(end - nShow + 1:end) + 1) * dt / 1000;
                for a = 1:A
                    x = C(c).cnt(eGroup(a), idx)';
                    y = filter(ones(smoothSteps, 1) / smoothSteps, 1, x);
                    r = y / (groupSize(eGroup(a)) * dt * 1e-3);
                    H(c).lineT(a).XData = tS;
                    H(c).lineT(a).YData = r(end - nShow + 1:end)';
                end
                H(c).axT.XLim = [max(0, tNow / 1000 - traceMs / 1000), ...
                    max(traceMs / 1000, tNow / 1000)];
            end
        end
        for c = 1:2
            colTitle{c}.Text = sprintf('%s,  t = %.2f s', colNames{c}, tNow / 1000);
        end
        drawnow limitrate;
    end

    function setParam(i, v)
        C(2).params.(info(i).name) = v;
    end

    function togglePause()
        if failed
            return;
        end
        if paused
            paused = false;
            pauseBtn.Text = 'Pause';
            startTimer();
            showMsg({'Running.'});
        else
            stopTimer();
            paused = true;
            pauseBtn.Text = 'Resume';
            showMsg({'Paused.'});
        end
    end

    function pauseRun(over)
        stopTimer();
        paused = true;
        pauseBtn.Text = 'Resume';
        redraw();
        lines = {sprintf(['Paused at t = %.1f ms: a group rate is above %d ' ...
            'spikes/s per cell in the %s column.'], stepCount * dt, rateLimit, ...
            strjoin(colNames(over), ' and '))};
        for c = find(over)
            lines = [lines, {sprintf('%s column parameters:', colNames{c})}, paramLines(c)]; %#ok<AGROW>
        end
        showMsg(lines);
    end

    function failSim(bad, tFail)
        failed = true;
        stopTimer();
        paused = true;
        pauseBtn.Text = 'Resume';
        pauseBtn.Enable = 'off';
        setPulseEnabled(false);
        redraw();
        lines = {sprintf(['Stopped at t = %.2f ms: the state is not finite or ' ...
            '|V| > 500 mV in the %s column. Both columns are kept. Press Reset to run again.'], ...
            tFail, strjoin(colNames(bad), ' and '))};
        for c = find(bad)
            lines = [lines, {sprintf('%s column parameters:', colNames{c})}, paramLines(c)]; %#ok<AGROW>
        end
        showMsg(lines);
    end

    function lines = paramLines(c)
        lines = cell(1, numel(info));
        for i = 1:numel(info)
            lines{i} = sprintf('%s = %s', info(i).name, fmt(C(c).params.(info(i).name)));
        end
    end

    function showMsg(lines)
        msgArea.Value = lines;
    end

    function startTimer()
        if isempty(tmr) || ~isvalid(tmr)
            return;
        end
        if ~strcmp(char(tmr.Running), 'on')
            lastTickT = tic;
            prevDone = 0;
            start(tmr);
        end
    end

    function stopTimer()
        if ~isempty(tmr) && isvalid(tmr) && strcmp(char(tmr.Running), 'on')
            stop(tmr);
        end
    end

    function stopAndDeleteTimer()
        if ~isempty(tmr) && isvalid(tmr)
            stopTimer();
            delete(tmr);
        end
    end
end

function styleMap(ax, titleText)
axis(ax, 'equal');
ax.XTick = [];
ax.YTick = [];
ax.Box = 'off';
ax.XColor = 'none';
ax.YColor = 'none';
title(ax, titleText, 'FontSize', 12, 'FontWeight', 'normal');
end

function [sld, ro] = sliderBlock(parent, col, labelText, lim, val)
%SLIDERBLOCK One labelled slider with a numeric readout, placed in a grid column.
g = uigridlayout(parent, [2 2], 'RowHeight', {30, 40}, ...
    'ColumnWidth', {'1x', 64}, 'Padding', 0, 'RowSpacing', 2, ...
    'ColumnSpacing', 6, 'BackgroundColor', [1 1 1]);
g.Layout.Row = 2;
g.Layout.Column = col;
lbl = uilabel(g, 'Text', labelText, 'FontSize', 11, 'WordWrap', 'on', ...
    'VerticalAlignment', 'bottom');
lbl.Layout.Row = 1;
lbl.Layout.Column = [1 2];
sld = uislider(g, 'Limits', lim, 'Value', min(max(val, lim(1)), lim(2)), ...
    'MajorTicks', lim, 'MinorTicks', []);
sld.Layout.Row = 2;
sld.Layout.Column = 1;
ro = uilabel(g, 'Text', fmt(val), 'HorizontalAlignment', 'right', 'FontSize', 12);
ro.Layout.Row = 2;
ro.Layout.Column = 2;
end

function s = fmt(v)
s = sprintf('%.4g', v);
end
