function atlas = fetchAtlas()
%FETCHATLAS Positions and names of 360 cortical regions (HCP-MMP atlas).
%   atlas.xyz      360-by-3 coordinates in mm (x left-right, y back-front, z down-up)
%   atlas.name     region names
%   atlas.side     'L' or 'R'
%   atlas.network  functional network of each region
%
%   The region table is part of the MathWorks example "Graph Signal Processing
%   and Brain Signal Analysis" (Signal Processing Toolbox). It is fetched once
%   with openExample into data/atlas (git-ignored) and is not redistributed here.

root = fileparts(fileparts(mfilename('fullpath')));
folder = fullfile(root, 'data', 'atlas');
file = fullfile(folder, 'data', 'example_gsp_brain_signal_analysis.mat');

if ~isfile(file)
    if ~isfolder(folder)
        mkdir(folder);
    end
    % openExample changes the current folder to its work folder. Package
    % folders are found relative to the current folder, so put it back.
    here = pwd;
    restore = onCleanup(@() cd(here));
    try
        openExample('signal/GraphSignalProcessingAndBrainSignalAnalysisExample', ...
            'workDir', folder);
    catch err
        % openExample copies the files first and then tries to open the editor,
        % which fails in batch mode. Only a missing file is a real failure.
        if ~isfile(file)
            rethrow(err);
        end
    end
end

s = load(file, 'brainRegions');
t = s.brainRegions;
atlas.xyz = t.Coordinates{:, :};
atlas.name = string(t.('Region Name'));
atlas.side = string(t.('Left or Right'));
atlas.network = string(t.Network);
end
