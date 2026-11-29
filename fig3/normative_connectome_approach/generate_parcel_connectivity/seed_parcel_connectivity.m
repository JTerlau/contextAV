function R = seed_parcel_connectivity(csv_file, seed_dir, output_dir, varargin)
    % SEED_PARCEL_CONNECTIVITY  Structural connectivity from each seed to every
    % parcel of an atlas (e.g. Schaefer, AAL, a custom label image), computed
    % from the normative connectome's fibres, using the ENDPOINT definition
    % (optionally also PASS-THROUGH, as a sensitivity check: 'PassThrough', true).
    %
    %   R = seed_parcel_connectivity('seeds.csv', '<run>/seed_rois', '<out>', ...
    %           'Atlas', '<atlas>.nii', 'LeadDir', '<lead_dbs>')
    %
    % Which fibres belong to a seed ('SeedRule')
    %   'pass' (default)  fibre has any point inside the seed ROI -- the same rule
    %                     Lead-DBS uses for the structural seed maps
    %   'end'             fibre has an ENDPOINT within 'SeedRadiusMM' of the seed ROI
    %
    % How a seed fibre is assigned to parcels
    %   endpoint      each of the fibre's two endpoints is assigned to the nearest
    %                 parcel within 'EndpointRadiusMM' (radial search; streamlines
    %                 stop at the grey/white boundary, short of the cortical ribbon)
    %   pass-through  every parcel any point of the fibre lies in (only computed
    %                 with 'PassThrough', true -- roughly doubles the runtime)
    %   A fibre counts at most once per parcel.
    %
    % Required inputs
    %   csv_file    seeds: subj (or subject), elec, X, Y, Z (+ optional group column)
    %   seed_dir    the run's seed_rois folder (<subj>_<elec>_roi.nii)
    %   output_dir  where results go
    %
    % Options
    %   'Atlas'             parcellation .nii in MNI152NLin2009bAsym (required).
    %                       Labels from a same-stem .txt ("<id> <name> ..."), else parcel_<id>.
    %   'LeadDir'           Lead-DBS install holding connectomes/dMRI/ (required)
    %   'Connectome'        default 'MGH-USC HCP 32 (Horn 2017)'
    %   'SeedRule'          'pass' | 'end'                        (default 'pass')
    %   'SeedRadiusMM'      for SeedRule 'end'                     (default 3)
    %   'EndpointRadiusMM'  radial search for endpoints            (default 3)
    %   'ExcludeSeedParcel' drop the parcel containing the seed     (default true)
    %   'PassThrough'       also compute the pass-through matrices  (default false)
    %   'GroupColumn'       CSV column for group-level summaries   (default '')
    %   'SPMDir'            SPM install ('' = SPM already on the path)
    %
    % Outputs (output_dir), rows = seeds, columns = parcels:
    %   sc_endpoint_counts.csv / sc_endpoint_prop.csv
    %   sc_passthrough_counts.csv / sc_passthrough_prop.csv   (only if PassThrough)
    %     prop = count / total fibres of that seed (profile comparable across seeds)
    %   sc_group_x_parcel.csv   per group & parcel: mean prop,
    %                           fraction of seeds with >= 1 fibre
    %   sc_seed_parcel_connectivity.mat   everything as arrays
    %
    % Needs: Image Processing Toolbox (bwdist); Statistics Toolbox (corr) only
    % with PassThrough.
    % Run on a compute node with memory for the whole connectome (like the
    % structural seed-map jobs).
    
        p = inputParser;
        p.addParameter('Atlas', '', @ischar);
        p.addParameter('LeadDir', '', @ischar);
        p.addParameter('Connectome', 'MGH-USC HCP 32 (Horn 2017)', @ischar);
        p.addParameter('SeedRule', 'pass', @(x) any(strcmpi(x, {'pass','end'})));
        p.addParameter('SeedRadiusMM', 3, @isnumeric);
        p.addParameter('EndpointRadiusMM', 3, @isnumeric);
        p.addParameter('ExcludeSeedParcel', true);
        p.addParameter('PassThrough', false);
        p.addParameter('GroupColumn', '', @ischar);
        p.addParameter('SPMDir', '', @ischar);
        p.parse(varargin{:});
        o = p.Results;  o.SeedRule = lower(o.SeedRule);
        if isempty(o.Atlas), error('Pass ''Atlas'' (a parcellation .nii).'); end
        if isempty(o.LeadDir), error('Pass ''LeadDir'' (the Lead-DBS install).'); end
        if ~isempty(o.SPMDir), addpath(genpath(o.SPMDir)); end
        if isempty(which('spm_vol')), error('SPM not on the MATLAB path: pass ''SPMDir''.'); end
        if ~exist(output_dir, 'dir'), mkdir(output_dir); end
        t0 = tic;
    
        % ---- 1. atlas, labels, nearest-parcel lookup -----------------------------
        Va = spm_vol(o.Atlas);  A = spm_read_vols(Va);  A(isnan(A)) = 0;  A = round(A);
        [ids, names] = read_labels(o.Atlas, A);  P = numel(ids);
        lab_of = zeros(max(A(:)) + 1, 1);  lab_of(ids + 1) = 1:P;   % atlas value -> 1..P
        Aidx = reshape(lab_of(A + 1), size(A));                     % parcel index per voxel
        vsz = mean(sqrt(sum(Va.mat(1:3,1:3).^2, 1)));               % voxel size (mm)
        [D, NN] = bwdist(Aidx > 0);                                 % distance to / index of nearest labelled voxel
        Anear = Aidx(NN);  Anear(D * vsz > o.EndpointRadiusMM) = 0; % dilated labels for endpoints
        fprintf('Atlas: %d parcels, %.2g mm voxels, endpoint search %g mm\n', P, vsz, o.EndpointRadiusMM);
    
        % ---- 2. seeds --------------------------------------------------------------
        T = readtable(csv_file, 'TextType', 'string');  vn = T.Properties.VariableNames;
        if ismember('subj', vn), subj = string(T.subj);
        elseif ismember('subject', vn), subj = string(T.subject);
        else, error('CSV needs a "subj" or "subject" column.');
        end
        elec = string(T.elec);  N = height(T);
        XYZ = [getnum(T.X) getnum(T.Y) getnum(T.Z)];
        if ~isempty(o.GroupColumn), grp = string(T.(o.GroupColumn)); else, grp = repmat("all", N, 1); end
        seedf = strings(N, 1);
        for i = 1:N
            seedf(i) = fullfile(seed_dir, sanitize_filename(subj(i) + "_" + elec(i)) + "_roi.nii");
        end
    
        % parcel of each seed centre (radial search) and distance to nearest parcel
        seed_pidx = zeros(N, 1);  seed_dist = nan(N, 1);
        for i = 1:N
            v = round(Va.mat \ [XYZ(i,:) 1]');
            if all(v(1:3)' >= 1 & v(1:3)' <= Va.dim(1:3))
                seed_pidx(i) = Anear(v(1), v(2), v(3));
                seed_dist(i) = D(v(1), v(2), v(3)) * vsz;
            end
        end
    
        % ---- 3. connectome: fibre endpoints and per-point parcels (once) ----------
        cfile = fullfile(o.LeadDir, 'connectomes', 'dMRI', o.Connectome, 'data.mat');
        if ~isfile(cfile), error('Connectome not found: %s', cfile); end
        fprintf('Loading %s ...\n', cfile);
        C = load(cfile, 'fibers', 'idx');  fibers = C.fibers;  idx = double(C.idx(:));  clear C
        last  = cumsum(idx);  first = last - idx + 1;               % rows of each fibre's two ends
        nF = numel(idx);
        fid = fibers(last, 4);                                      % fibre ID per fibre
        row_of = zeros(max(fid), 1);  row_of(fid) = 1:nF;           % fibre ID -> 1..nF
        endA = lookup_lab(fibers(first, 1:3), Va, Anear);           % endpoint parcels
        endB = lookup_lab(fibers(last,  1:3), Va, Anear);
        if o.PassThrough                                            % strict parcel per point
            ptlab = zeros(size(fibers, 1), 1, 'uint16');
            chunk = 5e6;
            for c = 1:chunk:size(fibers, 1)
                r = c:min(c + chunk - 1, size(fibers, 1));
                ptlab(r) = lookup_lab(fibers(r, 1:3), Va, Aidx);
            end
        end
        fprintf('  %d fibres, %d points (%.0f s)\n', nF, size(fibers, 1), toc(t0));
    
        % ---- 4. per seed -----------------------------------------------------------
        Cend = zeros(N, P);  Cpass = zeros(N, P);  nfib = zeros(N, 1);  found = false(N, 1);
        for i = 1:N
            if ~isfile(seedf(i))
                fprintf('[%d/%d] no seed ROI: %s\n', i, N, seedf(i));  continue
            end
            found(i) = true;
            V = spm_vol(char(seedf(i)));  S = spm_read_vols(V) > 0;
            if strcmp(o.SeedRule, 'pass')
                ids_i = fibres_through(fibers, V, S);
            else
                ids_i = fibres_ending_near(fibers(first,1:3), fibers(last,1:3), fid, V, S, o.SeedRadiusMM);
            end
            nfib(i) = numel(ids_i);
            if nfib(i) > 0
                rows = row_of(ids_i);
    
                % endpoint definition: parcels of the two ends, once per fibre
                e = [endA(rows) endB(rows)];
                e(e(:,1) == e(:,2), 2) = 0;              % both ends in one parcel -> count once
                e = e(e > 0);
                Cend(i, :) = accumarray(e(:), 1, [P 1])';
    
                % pass-through definition: every parcel the fibre visits, once per fibre
                if o.PassThrough
                    inF = ismember(fibers(:, 4), ids_i);
                    pl = [double(fibers(inF, 4)) double(ptlab(inF))];
                    pl = unique(pl(pl(:,2) > 0, :), 'rows');
                    Cpass(i, :) = accumarray(pl(:,2), 1, [P 1])';
                end
    
                if o.ExcludeSeedParcel && seed_pidx(i) > 0
                    Cend(i, seed_pidx(i)) = NaN;  Cpass(i, seed_pidx(i)) = NaN;
                end
            end
            if mod(i, 25) == 0 || i == N
                fprintf('[%d/%d] %.1f min\n', i, N, toc(t0)/60);
            end
        end
        Pend  = Cend  ./ max(nfib, 1);   % seeds with 0 fibres -> all-zero profile
        Ppass = Cpass ./ max(nfib, 1);
        Pend(~found, :) = NaN;  Ppass(~found, :) = NaN;  Cend(~found, :) = NaN;  Cpass(~found, :) = NaN;
    
        % ---- 5. group summaries ----------------------------------------------------
        G = table();
        frac = @(M) mean(conn01(M), 1, 'omitnan')';    % excluded (NaN) cells don't count
        for g = unique(grp, 'stable')'
            r = grp == g & found;
            gt = table(repmat(g, P, 1), ids(:), names(:), ...
                mean(Pend(r,:), 1, 'omitnan')', frac(Pend(r,:)), repmat(sum(r), P, 1), ...
                'VariableNames', {'group','parcel_id','parcel','endpoint_mean_prop', ...
                'endpoint_frac_connected','n_seeds'});
            if o.PassThrough
                gt.pass_mean_prop = mean(Ppass(r,:), 1, 'omitnan')';
                gt.pass_frac_connected = frac(Ppass(r,:));
            end
            G = [G; gt]; %#ok<AGROW>
        end
    
        % ---- 6. write ---------------------------------------------------------------
        seed_parcel = strings(N, 1);  seed_parcel(seed_pidx > 0) = names(seed_pidx(seed_pidx > 0));
        meta = table(subj, elec, XYZ(:,1), XYZ(:,2), XYZ(:,3), grp, found, nfib, seed_parcel, seed_dist, ...
            'VariableNames', {'subj','elec','X','Y','Z','group','seed_found','n_fibres', ...
                              'seed_parcel','dist_to_parcel_mm'});
        cols = matlab.lang.makeValidName(cellstr(names), 'ReplacementStyle', 'underscore');
        cols = matlab.lang.makeUniqueStrings(cols, meta.Properties.VariableNames);
        W = @(M, f) writetable([meta array2table(M, 'VariableNames', cols)], fullfile(output_dir, f));
        W(Cend, 'sc_endpoint_counts.csv');     W(Pend, 'sc_endpoint_prop.csv');
        if o.PassThrough
            W(Cpass, 'sc_passthrough_counts.csv'); W(Ppass, 'sc_passthrough_prop.csv');
        end
        writetable(G, fullfile(output_dir, 'sc_group_x_parcel.csv'));
    
        R = struct('endpoint_counts', Cend, 'endpoint_prop', Pend, 'seeds', meta, ...
                   'parcel_ids', ids, 'parcel_names', names, 'group', G, 'options', o);
        if o.PassThrough, R.pass_counts = Cpass;  R.pass_prop = Ppass; end
        save(fullfile(output_dir, 'sc_seed_parcel_connectivity.mat'), '-struct', 'R', '-v7.3');
    
        % agreement between the two definitions (per seed, across parcels)
        if o.PassThrough
            rho = nan(N, 1);
            for i = find(nfib > 0)'
                ok = ~isnan(Pend(i,:)) & ~isnan(Ppass(i,:));
                rho(i) = corr(Pend(i,ok)', Ppass(i,ok)', 'type', 'Spearman');
            end
            fprintf('\nEndpoint vs pass-through profile, median Spearman rho across seeds: %.2f\n', ...
                median(rho, 'omitnan'));
        end
        fprintf('Seeds with no fibres: %d / %d\n', sum(found & nfib == 0), sum(found));
        fprintf('Done in %.1f min -> %s\n', toc(t0)/60, output_dir);
    end
    
    % ---------------------------------------------------------------------------
    function F = conn01(M)
    % 1 where connected, 0 where not, NaN where excluded/missing
        F = double(M > 0);  F(isnan(M)) = NaN;
    end
    
    function L = lookup_lab(xyz, Va, lab)
    % parcel index (0 = none) of MNI points in a label volume on the atlas grid
        v = round(Va.mat \ [xyz ones(size(xyz,1), 1)]')';
        ok = all(v(:,1:3) >= 1 & v(:,1:3) <= Va.dim(1:3), 2);
        L = zeros(size(xyz,1), 1);
        L(ok) = lab(sub2ind(Va.dim(1:3), v(ok,1), v(ok,2), v(ok,3)));
    end
    
    function ids = fibres_through(fibers, V, S)
    % fibres with any point inside a non-zero voxel of seed S (Lead-DBS rule)
        [si, sj, sk] = ind2sub(size(S), find(S));
        mm = V.mat * [si sj sk ones(numel(si),1)]';
        lo = min(mm(1:3,:), [], 2)' - 2;  hi = max(mm(1:3,:), [], 2)' + 2;
        inbox = all(fibers(:,1:3) >= lo & fibers(:,1:3) <= hi, 2);
        pts = fibers(inbox, :);
        v = round(V.mat \ [pts(:,1:3) ones(size(pts,1),1)]')';
        ok = all(v(:,1:3) >= 1 & v(:,1:3) <= V.dim(1:3), 2);
        hit = false(size(pts,1), 1);
        hit(ok) = S(sub2ind(V.dim(1:3), v(ok,1), v(ok,2), v(ok,3)));
        ids = unique(pts(hit, 4));
    end
    
    function ids = fibres_ending_near(e1, e2, fid, V, S, radius_mm)
    % fibres with an endpoint within radius_mm of seed S
        vsz = mean(sqrt(sum(V.mat(1:3,1:3).^2, 1)));
        Sd = double(bwdist(S) * vsz <= radius_mm);      % seed dilated by radius
        ids = unique(fid(lookup_lab(e1, V, Sd) > 0 | lookup_lab(e2, V, Sd) > 0));
    end
    
    function [ids, names] = read_labels(atlas_file, A)
        [d, stem] = fileparts(atlas_file);  stem = regexprep(stem, '\.nii$', '');
        present = unique(A(A > 0));  txt = fullfile(d, [stem '.txt']);
        ids = present;  names = "parcel_" + string(present);
        if isfile(txt)
            L = splitlines(string(fileread(txt)));
            tok = regexp(L, '^\s*(\d+)\s+(\S+)', 'tokens', 'once');   % "<id> <name> [r g b ...]"
            tok = tok(~cellfun(@isempty, tok));
            tid = cellfun(@(t) str2double(t{1}), tok);
            tnm = string(cellfun(@(t) char(t{2}), tok, 'UniformOutput', false));
            [tf, loc] = ismember(ids, tid);
            names(tf) = tnm(loc(tf));
        else
            warning('No label file %s; parcels named parcel_<id>.', txt);
        end
        ids = ids(:)';  names = names(:)';
    end
    
    function s = sanitize_filename(s)
        s = string(s);  s = strtrim(s);
        s = regexprep(s, '[^\w\-]', '_');  s = regexprep(s, '_+', '_');
    end
    
    function v = getnum(c)
        if isnumeric(c), v = c; else, v = str2double(string(c)); end
    end