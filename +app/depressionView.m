function fig = depressionView(varargin)
%DEPRESSIONVIEW Healthy and depression-like two-area networks side by side.
%   fig = app.depressionView()
%   fig = app.depressionView('play')            start the treatment scenario at once
%   fig = app.depressionView('play', 'record')  and record it to runs/ as MP4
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

% Treatment timeline (illustrative). Its parameters live in treat.scenario.
scn = treat.scenario();
seed = scn.seed;
nPh = numel(scn.phaseS);
longBinMs = 100;      % bin of the whole-scenario plot, simulated ms
longYMax = 80;        % y axis of the whole-scenario plot, spikes/s
videoEveryMs = 100;   % one video frame per this much simulated time
videoFps = 10;        % with videoEveryMs = 100 the video plays at simulated speed
phaseCol = [0.93 0.93 0.93; 0.99 0.93 0.85; 0.98 0.86 0.76; 0.87 0.93 0.98];
footer = ['<b>' scn.disclaimer '</b><br>' caption];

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
scnOn = false;            % the scripted scenario is playing
loopDriven = false;       % ticks come from recordLoop, not from the timer
R = [];                   % stored scenario (treat.precompute), empty if none
repOn = false;            % showing the stored scenario instead of simulating
repPlaying = false;
repT = 0;                 % replay position, simulated ms
repLast = tic;
repBinSteps = 1;
scnEl = scn.el0;          % scripted leak reversal at the current step
nextPulseS = Inf;         % simulated s of the next scripted dlPFC pulse
nLong = round(scn.totalS * 1000 / longBinMs);
longCnt = zeros(A, nLong);
longEl = NaN(1, nLong);
pulseLog = zeros(1, 0);   % simulated ms of the scripted pulses so far
vid = [];
vidSize = [];
vidName = '';
nextFrameMs = 0;
iEl = find(strcmp({info.name}, 'VL_vACC_E'), 1);
iD = find(strcmp(areaNames, 'dlPFC'), 1);

fig = uifigure('Name', 'Two-area network: healthy vs depression-like', ...
    'Color', [1 1 1], 'Position', [40 40 1500 1000]);
fig.DeleteFcn = @(~, ~) stopAndDeleteTimer();
root = uigridlayout(fig, [6 1], 'RowHeight', {30, 72, '1x', 160, 30, 34}, ...
    'Padding', [16 10 16 10], 'RowSpacing', 8, 'BackgroundColor', [1 1 1]);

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

tlG = uigridlayout(root, [2 2], 'RowHeight', {'1x', 24}, 'ColumnWidth', {'1x', 430}, ...
    'Padding', 0, 'ColumnSpacing', 12, 'RowSpacing', 2, 'BackgroundColor', [1 1 1]);
tlG.Layout.Row = 2;
axTL = uiaxes(tlG);
axTL.Layout.Row = 1;
axTL.Layout.Column = 1;
phaseLbl = uilabel(tlG, 'Text', 'Manual mode. Press "Play treatment scenario".', ...
    'FontSize', 12, 'FontWeight', 'bold', 'WordWrap', 'on');
phaseLbl.Layout.Row = 1;
phaseLbl.Layout.Column = 2;
scrub = uislider(tlG, 'Limits', [0 scn.totalS], 'Value', 0, 'MajorTicks', [], ...
    'MinorTicks', [], 'Enable', 'off', ...
    'ValueChangingFcn', @(~, e) seekTo(e.Value * 1000, false), ...
    'ValueChangedFcn', @(s, ~) seekTo(s.Value * 1000, false));
scrub.Layout.Row = 2;
scrub.Layout.Column = 1;
spG = uigridlayout(tlG, [1 2], 'ColumnWidth', {'1x', 90}, 'Padding', 0, ...
    'ColumnSpacing', 6, 'BackgroundColor', [1 1 1]);
spG.Layout.Row = 2;
spG.Layout.Column = 2;
uilabel(spG, 'Text', 'Drag the slider to jump. Replay speed:', 'FontSize', 11, ...
    'HorizontalAlignment', 'right');
speedDd = uidropdown(spG, 'Items', {'1x', '2x', '5x', '10x', '20x'}, ...
    'ItemsData', [1 2 5 10 20], 'Value', 5);

main = uigridlayout(root, [5 2], 'RowHeight', {22, 160, 160, 120, 104}, ...
    'ColumnWidth', {'1x', '1x'}, 'Padding', 0, 'RowSpacing', 8, ...
    'ColumnSpacing', 28, 'BackgroundColor', [1 1 1]);
main.Layout.Row = 3;

axL = uiaxes(root);
axL.Layout.Row = 4;

pauseBtn = [];
resetBtn = [];
playBtn = [];
recChk = [];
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
        ctrlG = uigridlayout(main, [2 2], 'RowHeight', {30, 66}, ...
            'ColumnWidth', {'1x', '1x'}, 'Padding', 0, 'RowSpacing', 8, ...
            'ColumnSpacing', 16, 'BackgroundColor', [1 1 1]);
        ctrlG.Layout.Row = 5;
        ctrlG.Layout.Column = 2;
        btnG = uigridlayout(ctrlG, [1 4], 'ColumnWidth', {'1.7x', '1x', '1x', 120}, ...
            'Padding', 0, 'ColumnSpacing', 8, 'BackgroundColor', [1 1 1]);
        btnG.Layout.Row = 1;
        btnG.Layout.Column = [1 2];
        playBtn = uibutton(btnG, 'Text', 'Play treatment scenario', ...
            'FontWeight', 'bold', 'ButtonPushedFcn', @(~, ~) playScenario());
        playBtn.Layout.Column = 1;
        pauseBtn = uibutton(btnG, 'Text', 'Pause', ...
            'ButtonPushedFcn', @(~, ~) togglePause());
        pauseBtn.Layout.Column = 2;
        resetBtn = uibutton(btnG, 'Text', 'Reset', ...
            'ButtonPushedFcn', @(~, ~) startRun(false));
        resetBtn.Layout.Column = 3;
        recChk = uicheckbox(btnG, 'Text', 'Record video', 'Value', false);
        recChk.Layout.Column = 4;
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
msgArea.Layout.Row = 5;
capLbl = uilabel(root, 'Text', footer, 'Interpreter', 'html', 'FontSize', 11, ...
    'FontColor', [0.25 0.25 0.25], 'WordWrap', 'on', 'VerticalAlignment', 'top');
capLbl.Layout.Row = 6;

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

% Timeline bar: one block per phase and a moving cursor.
hold(axTL, 'on');
for k = 1:nPh
    xs = scn.edgesS([k k + 1 k + 1 k]);
    patch(axTL, xs, [0 0 1 1], phaseCol(k, :), 'EdgeColor', [0.55 0.55 0.55], ...
        'PickableParts', 'none');
    text(axTL, mean(scn.edgesS(k:k + 1)), 0.5, scn.names{k}, 'FontSize', 11, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'Color', [0.15 0.15 0.15]);
end
tlCursor = line(axTL, [0 0], [0 1], 'Color', [0.1 0.1 0.1], 'LineWidth', 3, ...
    'PickableParts', 'none');
axTL.XLim = [0 scn.totalS];
axTL.YLim = [0 1];
axTL.YTick = [];
axTL.XTick = scn.edgesS;
axTL.XTickLabel = compose('%g s', scn.edgesS);
axTL.Box = 'on';
axTL.FontSize = 9;

% Whole-scenario plot of the depression-like column.
hold(axL, 'on');
for k = 1:nPh
    xs = scn.edgesS([k k + 1 k + 1 k]);
    patch(axL, xs, [0 0 longYMax longYMax], phaseCol(k, :), 'EdgeColor', 'none', ...
        'FaceAlpha', 0.75, 'PickableParts', 'none');
    text(axL, scn.edgesS(k) + 0.4, longYMax * 0.93, ...
        sprintf('%s: %s', scn.names{k}, scn.notes{k}), 'FontSize', 9, ...
        'Color', [0.3 0.3 0.3], 'VerticalAlignment', 'top');
end
for k = 2:nPh
    line(axL, scn.edgesS([k k]), [0 longYMax], 'Color', [0.35 0.35 0.35], ...
        'LineWidth', 1, 'PickableParts', 'none');
end
lineL = gobjects(1, A);
for a = 1:A
    lineL(a) = line(axL, NaN, NaN, 'Color', areaCol(a, :), 'LineWidth', 1.6, ...
        'PickableParts', 'none');
end
pulseMarks = line(axL, NaN, NaN, 'LineStyle', 'none', 'Marker', 'v', 'MarkerSize', 5, ...
    'MarkerFaceColor', areaCol(iD, :), 'MarkerEdgeColor', 'none', 'PickableParts', 'none');
longCursor = line(axL, [0 0], [0 longYMax], 'Color', [0.1 0.1 0.1], 'LineWidth', 1.5, ...
    'PickableParts', 'none');
axL.XLim = [0 scn.totalS];
axL.YLim = [0 longYMax];
axL.Box = 'off';
axL.FontSize = 9;
ylabel(axL, 'spikes/s per cell');
axL.XTick = 0:10:scn.totalS;
axL.XTickLabel = compose('%g s', axL.XTick);
yyaxis(axL, 'right');
lineEl = line(axL, NaN, NaN, 'Color', [0.3 0.3 0.3], 'LineStyle', '--', 'LineWidth', 1.3, ...
    'PickableParts', 'none');
axL.YLim = [info(iEl).min - 0.05, info(iEl).max + 0.05];
axL.YColor = [0.3 0.3 0.3];
ylabel(axL, 'leak reversal (mV)');
yyaxis(axL, 'left');
axL.YColor = [0.15 0.15 0.15];
lgL = legend(axL, [lineL lineEl pulseMarks], ...
    [areaNames, {'scripted leak reversal (right axis)', 'dlPFC pulse'}], ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');
lgL.FontSize = 9;
lgL.AutoUpdate = 'off';

for c = 1:2
    for ax = [H(c).axTop, H(c).axSide, H(c).axN, H(c).axT]
        disableDefaultInteractivity(ax);
        ax.Toolbar.Visible = 'off';
    end
end
for ax = [axTL, axL]
    disableDefaultInteractivity(ax);
    ax.Toolbar.Visible = 'off';
end

tmr = timer('Name', 'depression-view', 'Tag', 'app.depressionView', ...
    'ExecutionMode', 'fixedSpacing', 'Period', tickPeriod, ...
    'BusyMode', 'drop', 'TimerFcn', @(~, ~) onTick());
loadReplay();
startRun(false);
if any(strcmp(varargin, 'play'))
    recChk.Value = any(strcmp(varargin, 'record'));
    playScenario();
end

    function startRun(play)
        % play = true starts the scripted scenario from time zero; false is
        % the manual mode with the sliders.
        stopTimer();
        closeVideo();
        loopDriven = false;
        repOn = false;
        repPlaying = false;
        scrub.Enable = 'off';
        scrub.Value = 0;
        scnOn = play;
        if play
            sld{iTau}.Value = min(max(scn.tau, info(iTau).min), info(iTau).max);
            ro{iTau}.Text = fmt(sld{iTau}.Value);
            sld{iEl}.Value = min(max(scn.el0, info(iEl).min), info(iEl).max);
            ro{iEl}.Text = fmt(sld{iEl}.Value);
            nextPulseS = scn.pulseEveryS;
            playBtn.Text = 'Restart scenario';
        else
            nextPulseS = Inf;
            playBtn.Text = 'Play treatment scenario';
            phaseLbl.Text = 'Manual mode. Press "Play treatment scenario".';
        end
        scnEl = scn.el0;
        setSlidersEnabled(~play);
        longCnt(:) = 0;
        longEl(:) = NaN;
        pulseLog = zeros(1, 0);
        nextFrameMs = 0;
        tlCursor.XData = [0 0];
        longCursor.XData = [0 0];
        for a = 1:A
            lineL(a).XData = NaN;
            lineL(a).YData = NaN;
        end
        lineEl.XData = NaN;
        lineEl.YData = NaN;
        pulseMarks.XData = NaN;
        pulseMarks.YData = NaN;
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
        if play
            if recChk.Value
                openVideo();
            end
            if isempty(vid)
                showMsg({['Scenario running live. This takes about 15 minutes. Run treat.precompute ' ...
                    'once to get a stored scenario that plays at any speed and can be scrubbed.']});
            else
                showMsg({sprintf('Scenario running. Recording to runs/%s', vidName)});
            end
        else
            showMsg({'Running.'});
        end
        redraw();
        if play && ~isempty(vid)
            recordLoop();
        else
            startTimer();
        end
    end

    function loadReplay()
        % A stored scenario is used only if it was computed with the current
        % scenario parameters.
        R = [];
        f = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'runs', 'scenario_replay.mat');
        if ~isfile(f)
            return;
        end
        try
            q = load(f, 'rep');
            if ~isequal(q.rep.sig, treat.signature(scn))
                return;
            end
            R = q.rep;
            repBinSteps = round(R.binMs / dt);
            R.nBins = size(R.cnt{2}, 2);
            R.g = cell(1, 2);
            for cc = 1:2
                R.g{cc} = zeros(G, R.nBins);
                for gg = 1:G
                    R.g{cc}(gg, :) = sum(R.cnt{cc}(groupIdx{gg}, :), 1);
                end
            end
            per = round(longBinMs / R.binMs);
            nL = floor(R.nBins / per);
            R.long = zeros(A, nL);
            for aa = 1:A
                R.long(aa, :) = sum(reshape(R.g{2}(eGroup(aa), 1:nL * per), per, nL), 1);
            end
            R.longEl = R.el(per:per:nL * per);
        catch
            R = [];
        end
    end

    function playScenario()
        if isempty(R)
            startRun(true);
        else
            startReplay();
        end
    end

    function startReplay()
        stopTimer();
        closeVideo();
        loopDriven = false;
        repOn = true;
        scnOn = true;
        failed = false;
        paused = false;
        for cc = 1:2
            C(cc).lastSpk = -Inf(N, 1);
            C(cc).cnt = zeros(G, capRate);
        end
        sld{iTau}.Value = min(max(scn.tau, info(iTau).min), info(iTau).max);
        ro{iTau}.Text = fmt(sld{iTau}.Value);
        setSlidersEnabled(false);
        setPulseEnabled(false);
        scrub.Enable = 'on';
        playBtn.Text = 'Restart scenario';
        pauseBtn.Text = 'Pause';
        pauseBtn.Enable = 'on';
        nL = size(R.long, 2);
        longCnt(:) = 0;
        longCnt(:, 1:nL) = R.long;
        longEl(:) = NaN;
        longEl(1:nL) = R.longEl;
        repT = 0;
        repLast = tic;
        if recChk.Value
            openVideo();
        end
        if isempty(vid)
            repPlaying = true;
            showMsg({'Replaying the stored scenario. Drag the slider under the timeline to jump to any moment.'});
            seekTo(0, true);
            startTimer();
        else
            recordReplay();
        end
    end

    function replayTick()
        if ~repPlaying
            return;
        end
        el = toc(repLast);
        repLast = tic;
        seekTo(repT + el * 1000 * speedDd.Value, true);
        speedLbl.Text = sprintf('Replay of a stored run at %gx', speedDd.Value);
        if repT >= scn.totalS * 1000
            repPlaying = false;
            pauseBtn.Text = 'Replay';
            showMsg({'Replay finished. Drag the slider under the timeline to look at any moment.'});
        end
    end

    function seekTo(tMs, moveSlider)
        % Show the stored scenario at simulated time tMs by filling the same
        % buffers the live simulation fills, then drawing as usual.
        if ~repOn
            return;
        end
        b = max(1, min(R.nBins, round(tMs / R.binMs)));
        repT = max(0, min(tMs, scn.totalS * 1000));
        stepCount = b * repBinSteps;
        nF = ceil(fadeMs / R.binMs);
        bs = max(1, b - nF + 1):b;
        nT = ceil((traceMs + smoothMs) / R.binMs);
        bT = max(1, b - nT + 1):b;
        for cc = 1:2
            fired = R.cnt{cc}(:, bs) > 0;
            last = max(fired .* (bs * R.binMs), [], 2);
            last(last == 0) = -Inf;
            C(cc).lastSpk = last;
            C(cc).cnt(:) = 0;
            % Each bin's count goes on the bin's last step, so sums over a
            % window of steps equal sums over the bins inside it.
            C(cc).cnt(:, mod(bT * repBinSteps - 1, capRate) + 1) = R.g{cc}(:, bT);
        end
        scnEl = R.el(b);
        pulseLog = R.pulses;
        if moveSlider
            scrub.Value = repT / 1000;
        end
        redraw();
    end

    function recordReplay()
        % Render the stored scenario to video, one frame per videoEveryMs.
        loopDriven = true;
        repPlaying = false;
        myVid = vid;
        showMsg({sprintf('Rendering the stored scenario to runs/%s', vidName)});
        tR = 0;
        while isvalid(fig) && repOn && isequal(vid, myVid) && tR <= scn.totalS * 1000
            seekTo(tR, true);
            drawnow;
            writeVideoFrame();
            tR = tR + videoEveryMs;
        end
        if isvalid(fig) && isequal(vid, myVid)
            closeVideo();
            loopDriven = false;
            pauseBtn.Text = 'Replay';
            showMsg({sprintf('Video saved to runs/%s. Drag the slider to look at any moment.', vidName)});
        end
    end

    function recordLoop()
        % While recording, the ticks run from this loop on the main thread.
        % Taking a window frame inside a timer callback froze MATLAB after a
        % minute or two. Buttons still work: their callbacks run at drawnow.
        loopDriven = true;
        myVid = vid;
        while isvalid(fig) && scnOn && ~failed && isequal(vid, myVid)
            if paused
                pause(0.1);
            else
                onTick();
                drawnow;
            end
        end
        if isvalid(fig) && (isempty(vid) || isequal(vid, myVid))
            loopDriven = false;
        end
    end

    function pulse(a)
        if failed
            return;
        end
        pulseAt(a, stepCount * dt, pulseMs);
        showMsg({sprintf('%s task pulse: %d ms in both columns.', areaNames{a}, pulseMs)});
    end

    function pulseAt(a, tMs, lenMs)
        % The one place that switches a task pulse on, for the buttons and
        % for the scripted scenario.
        pulseEnd(a) = tMs + lenMs;
    end

    function setSlidersEnabled(on)
        for i = 1:numel(info)
            if on
                sld{i}.Enable = 'on';
            else
                sld{i}.Enable = 'off';
            end
        end
    end

    function finishScenario()
        % End of the script: keep everything on screen and hand back control.
        stopTimer();
        scnOn = false;
        paused = true;
        pauseBtn.Text = 'Resume';
        playBtn.Text = 'Play treatment scenario';
        setSlidersEnabled(true);
        redraw();
        closeVideo();
        phaseLbl.Text = sprintf('Scenario finished at %g s.', scn.totalS);
        if isempty(vidName)
            showMsg({'Scenario finished. Resume continues in manual mode at the final values.'});
        else
            showMsg({sprintf('Scenario finished. Video saved to runs/%s', vidName)});
        end
    end

    function openVideo()
        vid = [];
        vidSize = [];
        vidName = '';
        try
            runsDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'runs');
            if ~isfolder(runsDir)
                mkdir(runsDir);
            end
            name = ['treatment_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) '.mp4'];
            v = VideoWriter(fullfile(runsDir, name), 'MPEG-4');
            v.FrameRate = videoFps;
            v.Quality = 90;
            open(v);
            vid = v;
            vidName = name;
            % A resize in the middle of a recording would change the frame size.
            fig.Resize = 'off';
        catch err
            vid = [];
            vidName = '';
            recChk.Value = false;
            showMsg({'Video recording is not available, playing without it:', err.message});
        end
    end

    function writeVideoFrame()
        fr = getframe(fig);
        img = fr.cdata;
        if isempty(vidSize)
            % MPEG-4 needs even frame dimensions.
            vidSize = 2 * floor([size(img, 1), size(img, 2)] / 2);
        end
        out = 255 * ones(vidSize(1), vidSize(2), 3, 'uint8');
        h = min(vidSize(1), size(img, 1));
        w = min(vidSize(2), size(img, 2));
        out(1:h, 1:w, :) = img(1:h, 1:w, :);
        writeVideo(vid, out);
    end

    function closeVideo()
        if ~isempty(vid)
            try
                close(vid);
            catch
            end
            vid = [];
            if isvalid(fig)
                fig.Resize = 'on';
            end
        end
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
        if repOn
            try
                replayTick();
            catch err
                stopTimer();
                repPlaying = false;
                showMsg({'Replay stopped by an error:', err.message});
            end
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
            closeVideo();
            showMsg({'Stopped by an error:', err.message});
        end
    end

    function nDone = runBatch()
        nDone = 0;
        tb = tic;
        while toc(tb) < budget
            k = stepCount + nDone;
            tNow = k * dt;
            if scnOn
                tS = tNow / 1000;
                if tS >= scn.totalS
                    stepCount = stepCount + nDone;
                    nDone = 0;
                    finishScenario();
                    return;
                end
                scnEl = scn.el(tS);
                C(2).params.(info(iEl).name) = scnEl;
                if tS >= nextPulseS
                    pulseAt(iD, tNow, scn.pulseMs);
                    pulseLog(end + 1) = tNow; %#ok<AGROW>
                    nextPulseS = nextPulseS + scn.pulseEveryS;
                end
            end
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
                gc = accumarray(unitGroup, double(spk{c}), [G 1]);
                C(c).cnt(:, mod(k, capRate) + 1) = gc;
                if c == 2 && scnOn
                    b = floor(tNow / longBinMs) + 1;
                    if b <= nLong
                        longCnt(:, b) = longCnt(:, b) + gc(eGroup);
                        longEl(b) = scnEl;
                    end
                end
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
        if scnOn
            tS = min(tNow / 1000, scn.totalS);
            ph = scn.phaseAt(tS);
            tlCursor.XData = [tS tS];
            longCursor.XData = [tS tS];
            phaseLbl.Text = sprintf('%s: %s.  Leak reversal %.3f mV', ...
                scn.names{ph}, scn.notes{ph}, scnEl);
            sld{iEl}.Value = min(max(scnEl, info(iEl).min), info(iEl).max);
            ro{iEl}.Text = fmt(scnEl);
        end
        nb = min(nLong, floor(tNow / longBinMs));
        if repOn
            nb = find(~isnan(longEl), 1, 'last');
        end
        if nb > 0 && any(~isnan(longEl(1:nb)))
            xb = ((1:nb) - 0.5) * longBinMs / 1000;
            for a = 1:A
                r = longCnt(a, 1:nb) / (groupSize(eGroup(a)) * longBinMs * 1e-3);
                lineL(a).XData = xb;
                lineL(a).YData = movmean(r, round(1000 / longBinMs));
            end
            lineEl.XData = xb;
            lineEl.YData = longEl(1:nb);
            pulseMarks.XData = pulseLog / 1000;
            pulseMarks.YData = repmat(longYMax * 0.06, size(pulseLog));
        end
        if isempty(vid)
            drawnow limitrate;
        else
            drawnow;
            if ~repOn && tNow >= nextFrameMs
                writeVideoFrame();
                nextFrameMs = nextFrameMs + videoEveryMs * max(1, ceil((tNow - nextFrameMs + 1e-9) / videoEveryMs));
            end
        end
    end

    function setParam(i, v)
        C(2).params.(info(i).name) = v;
    end

    function togglePause()
        if failed
            return;
        end
        if repOn
            if repPlaying
                repPlaying = false;
                pauseBtn.Text = 'Replay';
                showMsg({'Replay paused. Drag the slider to look at any moment.'});
            else
                if repT >= scn.totalS * 1000
                    repT = 0;
                end
                repLast = tic;
                repPlaying = true;
                pauseBtn.Text = 'Pause';
                showMsg({'Replaying the stored scenario.'});
                startTimer();
            end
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
        closeVideo();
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
        closeVideo();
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
        if isempty(tmr) || ~isvalid(tmr) || loopDriven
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
        closeVideo();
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
