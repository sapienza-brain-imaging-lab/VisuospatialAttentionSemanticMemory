% Group-level DCM statistics reported in the paper, recomputed with SPM (SPM25) from the files of this repository.
% Run from anywhere (SPM25 on the MATLAB path): the paths are relative to the location of this script (code/).
%
% All the statistics are Bayesian and are computed by SPM functions:
% 1. Driving inputs. Bayesian model reduction (BMR) of the group-level (PEB) model of the C matrix over all
%    2^7 = 128 combinations of the seven inputs, and Bayesian model averaging (BMA):
%    [BMA, BMR] = spm_dcm_peb_bmc(PEB). BMA.Pp is the posterior probability that each input is present
%    (free energy of the reduced models with vs without the input).
% 2. Single-input model (attention -> PEF, semantic -> LaP, combined -> aINS) vs full model, estimated separately on
%    the same time series: Bayesian model comparison of the first-level free energies, fixed and random effects
%    (spm_dcm_bmc, which calls spm_BMS).
% 3. Combined vs single condition (Bayesian contrasts): within the reported model, posterior probability that the
%    modulation of a connection is greater (or smaller) in the combined than in the single condition, from the
%    posterior density of the contrast c (combined - single) under the group-level (PEB) model of the B matrix before
%    reduction, N(c'Ep, c'Cp c), as in the 'contrast of connections' option of spm_dcm_review:
%    1 - spm_Ncdf(0, c'Ep, c'Cp c); for the connections whose modulation is reliable (BMA Pp > .95) in the combined
%    or in the single condition.
%
% Regions (order of the DCM matrices): 1 aINS, 2 FEF, 3 IFG, 4 LaP, 5 PEF (lIPS), 6 ITL.
% Conditions: 1 attention, 2 semantic, 3 combined (combo). B(target, source, condition), C(region, condition).

root        = fileparts(fileparts(mfilename('fullpath')));
modelFull   = 'conditionsrtLHsharedAINScomboALL';   % reported model (time series adjusted for reaction time)
modelSingle = 'conditionsrtLH';                     % single-input model
peb   = @(m, x) fullfile(root, 'dcm', m, 'group', ['task-sematt_space-fsLR_desc-matrix' x '_peb.mat']);
first = @(m) dir(fullfile(root, 'dcm', m, 'first-level', 'sub-*_dcm.mat'));
reg   = {'aINS', 'FEF', 'IFG', 'LaP', 'PEF', 'ITL'};
cnd   = {'attention', 'semantic', 'combined'};

%% 1. Driving inputs
S = load(peb(modelFull, 'C'), 'PEB');
[BMA, BMR] = spm_dcm_peb_bmc(S.PEB);
fprintf('\n1. DRIVING INPUTS: Bayesian model reduction over %d combinations of inputs (spm_dcm_peb_bmc)\n', numel(BMR.P));
lab = cell(1, numel(BMA.Pnames));
for a = 1:numel(BMA.Pnames)
    ij     = sscanf(BMA.Pnames{a}, 'C(%d,%d)');
    lab{a} = sprintf('%s -> %s', cnd{ij(2)}, reg{ij(1)});
    fprintf('   %-21s Ep = %6.3f   Pp = %.3f\n', lab{a}, full(BMA.Ep(a)), full(BMA.Pp(a)));
end
off = logical(full(BMR.K));                          % reduced models x inputs (true = input switched off)
[Pbest, best] = max(BMR.P);
fprintf('   most probable model: P = %.3f; inputs: %s\n', Pbest, strjoin(lab(BMR.k(~off(best, :))), ', '));
inSingle = ismember(BMA.Pnames(BMR.k), {'C(5,1)', 'C(4,2)', 'C(1,3)'});   % inputs of the single-input model
row = find(all(off == ~inSingle(:)', 2));
fprintf('   inputs of the single-input model: P = %.3f (rank %d of %d)\n', BMR.P(row), sum(BMR.P > BMR.P(row)) + 1, numel(BMR.P));

%% 2. Single-input vs full model
f1 = first(modelSingle);
f2 = first(modelFull);
assert(isequal({f1.name}, {f2.name}), 'The two models do not have the same participants.');
GCM = cell(numel(f1), 2);                            % participants x models
for i = 1:numel(f1)
    GCM{i, 1} = loadDCM(fullfile(f1(i).folder, f1(i).name));
    GCM{i, 2} = loadDCM(fullfile(f2(i).folder, f2(i).name));
end
[post, expr, ~, pxp, bor, F] = spm_dcm_bmc(GCM);
fprintf('\n2. SINGLE-INPUT vs FULL MODEL: first-level free energies of %d participants (spm_dcm_bmc)\n', size(F, 1));
fprintf('   fixed effects: log Bayes factor (single - full) = %.1f; posterior probabilities %.3f (single), %.3f (full)\n', ...
    sum(F(:, 1) - F(:, 2)), post);
fprintf('   single-input model better in %d of %d participants\n', sum(F(:, 1) > F(:, 2)), size(F, 1));
fprintf('   random effects: expected frequencies %.2f (single), %.2f (full); protected exceedance probabilities %.2f, %.2f; BOR %.2f\n', ...
    expr, pxp, bor);

%% 3. Combined vs single condition
S   = load(peb(modelFull, 'B'), 'PEB');
PEB = S.PEB;
BMA = spm_dcm_peb_bmc(PEB);                          % BMR and BMA of the B matrix (reliable modulations: Pp > .95)
qE  = full(spm_vec(PEB.Ep));                         % posterior of the group-level model before reduction (group mean)
qC  = full(PEB.Cp);
np  = numel(qE);
fprintf('\n3. COMBINED vs SINGLE CONDITION: posterior probability of the difference (Bayesian contrasts, PEB of B)\n');
for a = 1:numel(PEB.Pnames)
    ijk = sscanf(PEB.Pnames{a}, 'B(%d,%d,%d)');
    if numel(ijk) ~= 3 || ijk(3) ~= 3, continue, end         % modulations of the combined condition
    for k = 1:2                                                % attention, semantic
        b = find(strcmp(PEB.Pnames, sprintf('B(%d,%d,%d)', ijk(1), ijk(2), k)));
        if isempty(b) || max(BMA.Pp([a b])) <= .95, continue, end
        c  = zeros(np, 1);
        c(a) = 1; c(b) = -1;                                   % contrast: combined - single
        Ec = c' * qE;                                          % posterior density of the contrast: N(Ec, Vc)
        Vc = c' * qC * c;
        PP = 1 - spm_Ncdf(0, Ec, Vc);                          % P(combined > single), as in spm_dcm_review
        if Ec > 0, rel = '>'; else, rel = '<'; PP = 1 - PP; end
        fprintf('   %4s -> %-4s  combined %6.2f | %-9s %6.2f | difference %5.2f (sd %.2f) | P(combined %s %s) = %.4f\n', ...
            reg{ijk(2)}, reg{ijk(1)}, qE(a), cnd{k}, qE(b), Ec, sqrt(Vc), rel, cnd{k}, PP);
    end
end

function DCM = loadDCM(file)
D   = load(file, 'DCM');
DCM = D.DCM;
if iscell(DCM), DCM = DCM{1}; end                    % the pipeline saves DCM as a 1x1 cell
end
