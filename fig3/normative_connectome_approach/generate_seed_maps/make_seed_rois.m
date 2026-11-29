function make_seed_rois(csv_file, outdir, radius_mm, lead_root, spm_root)
% MAKE_SEED_ROIS  Spherical seed ROIs from MNI coordinates (Stage 1).
%
%   make_seed_rois(csv_file, outdir, radius_mm, lead_root, spm_root)
%
% Inputs
%   csv_file   CSV with one seed per row and columns
%                 subj (or subject), elec, X, Y, Z
%              'elec' is any identifier unique within a subject (an electrode
%              contact, a region label, ...). X/Y/Z are MNI152NLin2009bAsym mm.
%   outdir     folder for the ROI .nii files (created if missing)
%   radius_mm  sphere radius in mm                          (default 3)
%   lead_root  Lead-DBS install                             (required)
%   spm_root   SPM install ('' if SPM is already on the path)
%
% Output: one ROI per row, <subj>_<elec>_roi.nii, in outdir. Characters other
% than letters, digits, '_' and '-' in the name are replaced by '_'; every
% later step uses the same rule to find a row's files.
%
% Rows that fail are reported and skipped; the function errors only if no ROI
% at all could be written, so a SLURM dependency chain stops.

    if nargin < 3 || isempty(radius_mm), radius_mm = 3; end
    if nargin < 4 || isempty(lead_root)
        error('make_seed_rois: pass the Lead-DBS install (lead_root).');
    end
    if nargin < 5, spm_root = ''; end
    crop = 1;

    t_start = tic;
    fprintf('\n=== ROI GENERATION START ===\n');
    fprintf('Start time : %s\n', datestr(now));
    fprintf('CSV        : %s\n', csv_file);
    fprintf('Output dir : %s\n', outdir);
    fprintf('Radius     : %g mm\n\n', radius_mm);

    template_file = fullfile(lead_root, 'templates', 'space', ...
        'MNI152NLin2009bAsym', 't1.nii');

    addpath(genpath(lead_root));
    if ~isempty(spm_root), addpath(genpath(spm_root)); end
    fprintf('Lead-DBS : %s\n', which('ea_spherical_roi'));
    fprintf('SPM      : %s\n\n', which('spm_vol'));
    if isempty(which('ea_spherical_roi')), error('Lead-DBS not found under %s', lead_root); end
    if isempty(which('spm_vol')), error('SPM not on the MATLAB path (pass spm_root).'); end

    if ~exist(outdir, 'dir'), mkdir(outdir); end

    data = readtable(csv_file, 'TextType', 'string');
    vn = data.Properties.VariableNames;
    if ismember('subj', vn)
        subj_all = string(data.subj);
    elseif ismember('subject', vn)
        subj_all = string(data.subject);
    else
        error('CSV must contain a "subj" or "subject" column. Found: %s', strjoin(vn, ', '));
    end

    n_total = height(data);
    fprintf('Total seeds: %d\n\n', n_total);
    fail_idx = [];

    for i = 1:n_total
        iter_start = tic;
        try
            roi_name   = sanitize_filename(subj_all(i) + "_" + string(data.elec(i)));
            coords     = [data.X(i), data.Y(i), data.Z(i)];
            outputFile = fullfile(outdir, roi_name + "_roi.nii");
            ea_spherical_roi(char(outputFile), coords, radius_mm, crop, char(template_file));
            fprintf('[%d/%d] OK | %s | (%.2f s)\n', i, n_total, roi_name, toc(iter_start));
            if mod(i, 50) == 0
                fprintf('--- Progress: %.1f%% | Elapsed: %.1f min ---\n\n', ...
                    100*i/n_total, toc(t_start)/60);
            end
        catch ME
            fail_idx(end+1) = i; %#ok<AGROW>
            fprintf('[%d/%d] ERROR | row %d | %s\n', i, n_total, i, ME.message);
        end
    end

    fprintf('\n=== FINISHED ===\n');
    fprintf('Total time : %.2f minutes\n', toc(t_start)/60);
    fprintf('Success    : %d\n', n_total - numel(fail_idx));
    fprintf('Failed     : %d\n', numel(fail_idx));
    if ~isempty(fail_idx)
        fprintf('Failed row indices: %s\n', mat2str(fail_idx));
    end
    if numel(fail_idx) == n_total
        error('make_seed_rois:noOutputs', 'No ROIs were created.');
    end
end

% ---------------------------------------------------------------------------
function s = sanitize_filename(s)
    s = string(s);
    s = strtrim(s);
    s = regexprep(s, '[^\w\-]', '_');
    s = regexprep(s, '_+', '_');
end
