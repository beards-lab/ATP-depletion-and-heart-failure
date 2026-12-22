function runFitBatch(name, nw)
%RUNFITBATCH  Entry point for a background matlab -batch fit: path, pool of NW workers, fitLand(NAME).
root = fullfile(fileparts(mfilename('fullpath')), '..', '..');
cd(root);  addpath(genpath(root));
delete(gcp('nocreate'));  parpool('local', nw);
cd(fileparts(mfilename('fullpath')));
F = fitLand(name);
fprintf('DONE %s cost %.5f factors %s\n', name, F.cost, mat2str(F.factor', 4));
end
