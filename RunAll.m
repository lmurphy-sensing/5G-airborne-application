% Open this file in the MATLAB Editor and press Run.
% Set false to skip the optional electromagnetic solver.
useAntennaSolver = exist('helix','class') == 8;
studyResults = runStudy(useAntennaSolver);
