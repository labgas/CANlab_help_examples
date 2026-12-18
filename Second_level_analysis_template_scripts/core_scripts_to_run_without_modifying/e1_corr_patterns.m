%% e1_corr_patterns.m
% 
% 
% *USAGE*
% 
% This script calculates, thresholds, and plots correlation maps
% between all pairwise combinations of condition or contrast images using
% the searchlight approach: for every voxel, the voxels within a sphere
% (searchlight_radius_corr voxels) form a local pattern in each of the two
% images, and the correlation between the two patterns is written to that
% voxel. It calls plugin_searchlight_correlation.m (same folder).
%
% Two levels (corr_level_corr):
%
%   'group'  (default) correlate the group-MEAN images: one map per pair,
%            describing how similar the average local patterns are.
%            Descriptive: thresholded on r (r_threshold_corr) only, because
%            the per-sphere p-values ignore that the voxels in a sphere are
%            not independent.
%
%   'within' correlate the two images WITHIN each subject (images paired by
%            subject), Fisher-z the per-subject maps and test them against 0
%            across subjects (one-sample t-test). The map shows the mean r;
%            a voxel is shown when its mean r exceeds r_threshold_corr AND
%            the t-test survives FDR at q_threshold_corr. This is the level
%            to use for inference. Pearson or Spearman only (Kendall per
%            subject and sphere would take hours).
%
%   Time per pair on 195 subjects x 62,664 voxels (radius 4): Pearson 3 s
%   (group) and 12 s (within); Kendall 20 s (group); Spearman ~11 min
%   (within), because ranks are taken per sphere - with 8 conditions that is
%   28 pairs, ~5 h, so prefer Pearson at the within level.
%
% WHY v1.3 DOES NOT CALL CanlabCore's searchlight_correlation()
%
%   Up to v1.2 this script called searchlight_correlation(), which has two
%   defects (CanlabCore as of 2026-12-18):
%   1. it indexes the voxels x images matrix with a one-image-long logical
%      index, which MATLAB applies to the FIRST COLUMN only: every map
%      correlated subject 1's images and ignored all others (verified:
%      identical to subject 1's map, max |dr| = 0);
%   2. its voxel coordinates are unsigned integers, so coordinate differences
%      below the seed saturate at 0 and the "sphere" took in every voxel at
%      lower x, y and z, at any distance.
%   Results from v1.2 and earlier are therefore not interpretable.
% 
% Run this script headless from the Linux command line (the default), which
% publishes the html report and fails loudly if the script errors:
%
%   /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
%       -s <proj>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
%       <proj>_secondlevel_m<M>_s<N>_e1_corr_patterns
%
% Or, interactively from the Matlab terminal (use this when you want
% higher-resolution figures, or are debugging):
%
%   LaBGAScore_prov_publish('e1_corr_patterns', htmlsavedir)
%
% NOTE: publish() catches a script error into the html and returns normally, so
% a crashed run looks exactly like a successful one. Prefer the routes above,
% which read the report back and check for a caught error, over a bare
% publish('e1_corr_patterns','outputDir',htmlsavedir).
% 
% 
% *MANDATORY OPTIONS TO BE SPECIFIED IN THIS SCRIPT*
% 
% * mygroupnamefield = 'conditions'/'contrasts';      calculate correlations between conditions or contrasts defined in DAT  
%
% * results_suffix = '';                              adds a suffix of your choice to .mat file with results that will be saved
% 
% *NOTES* 
%   1. do NOT delete the results_suffix option, leave empty if not needed
%   2. do NOT use to add a suffix specifying the scaling or masking option, this will be added automatically
% 
%
% *CUSTOM OPTIONS FOR THIS SCRIPT SET IN A2 SCRIPT*
%
% NOTE:
%       defaults are specified in a2_set_default_options for any given model,
%       but if you want to run the same model with different options, you can
%       make a copy of this script with a letter index (e.g. _s6a_) and
%       change the default option below
%
% * r_threshold_corr = 0.xx;                          r threshold for correlation coeffs
%
% * corr_type = 'Pearson'/'Spearman'/'Kendall';
%
% * corr_level_corr = 'group'/'within';               see USAGE; default 'group'
%
% * searchlight_radius_corr = 4;                      sphere radius in VOXELS (not mm: 4 voxels
%                                                     is 8 mm on 2 mm data); default 4
%
% * q_threshold_corr = 0.05;                          FDR q for the 'within' level; default 0.05
%
% 
% *COPY OPTIONS FROM PREP_3a_ SCRIPT IF DIFFERENT FROM DEFAULTS SET IN A2
% SCRIPT*
% 
% * atlasname_glm = 'atlas_name';
%
% * maskname_glm = 'mask_name';
%
% * myscaling_glm = 'raw/scaled';
% 
% -------------------------------------------------------------------------
% 
% author: Lukas Van Oudenhove
%
% date:   KU Leuven, February, 2023
% 
% -------------------------------------------------------------------------
%
% e1_corr_patterns.m            v1.3
%
% last modified: 2026/12/18
%
% v1.3 (2026/12/18): searchlight via plugin_searchlight_correlation
%   (searchlight_correlation correlated subject 1 only, with a distorted
%   sphere; see USAGE); corr_level_corr 'group'/'within' with across-subject
%   FDR inference at the within level; corr_type now applies to every pair
%   (it was dropped after the first pair of each row); mask resampled with
%   plugin_resample_mask_to_data (a bare resample_space + apply_mask dilated
%   it by a voxel on another grid); no mask no longer errors.
% 
% 
%% GET AND SET OPTIONS
% -------------------------------------------------------------------------

% GET MODEL-SPECIFIC PATHS AND OPTIONS
% Remember where the study's own setup put the results, so the call below can be
% checked against it (see the guard immediately after).
resultsdir_before_setup = '';
if exist('resultsdir','var'), resultsdir_before_setup = resultsdir; end


a_set_up_paths_always_run_first;


% GUARD: did the path setup just move the output directory?
%
% This line is meant to be replaced, in a study's copy, by that study's own
% s0 (e.g. mystudy_secondlevel_m2a_s0_a_set_up_paths_always_run_first). Left
% as the generic call, it RE-DERIVES resultsdir - typically from the
% FIRST-LEVEL model name - and silently overwrites whatever the study's setup
% had already set. Every result then lands in a different model's directory
% while the published report still goes to the right one, so the split is easy
% to miss. This has happened three times: proj_discoverie's SVM wrote into
% secondlevel/model_2_basic, proj_moodbugs wrote into secondlevel/model_3_basic,
% and all seven core scripts of a new discoverie model were about to do the same.
if ~isempty(resultsdir_before_setup) && ~strcmp(resultsdir_before_setup, resultsdir)
    error(['\nPATH SETUP MOVED THE RESULTS DIRECTORY.\n\n' ...
           '  before: %s\n  after : %s\n\n' ...
           'The generic a_set_up_paths_always_run_first re-derived resultsdir and\n' ...
           'discarded the one your study setup had set. In your copy of this script,\n' ...
           'replace that call with your study''s own s0 path script.\n'], ...
           resultsdir_before_setup, resultsdir);
end

% NOTES 
%   1. CHANGE THIS TO THE MODEL-SPECIFIC VERSION OF THIS SCRIPT
%   2. THIS WILL ALSO AUTOMATICALLY CALL A2_SET_DEFAULT_OPTIONS

% SET MANDATORY OPTIONS

mygroupnamefield = 'conditions'; 
results_suffix = '';                            % adds a suffix of your choice to .mat file with results that will be saved

% CUSTOM OPTIONS FOR THIS SCRIPT SET IN A2 SCRIPT 

% r_threshold_corr = 0.xx;                      % r threshold for correlation coeffs 
% corr_type = 'Pearson'/'Spearman'/'Kendall';
% corr_level_corr = 'group'/'within';
% searchlight_radius_corr = 4;
% q_threshold_corr = 0.05;

% NOTES
%   1. do NOT delete the results_suffix option, leave empty if not needed
%   2. do NOT use to add a suffix specifying the scaling or masking option, this will be added automatically

% COPY OPTIONS FROM PREP_3a_ SCRIPT IF DIFFERENT FROM DEFAULTS SET IN A2 SCRIPT

% atlasname_glm = 'atlas_name';
% maskname_glm = 'mask_name';
% myscaling_glm = 'raw/scaled';


%% GET MASKING OPTION
% -------------------------------------------------------------------------

clear mask % v1.3: a mask left in the workspace by an earlier script must not be applied silently

if exist('atlasname_glm','var') && ~isempty(atlasname_glm) && exist(atlasname_glm, 'file')

    if contains(atlasname_glm,'.mat')
        
        load(atlasname_glm);
        clear mask
        
        [~,maskname_short] = fileparts(atlasname_glm);
        mask_string = sprintf('masked with %s', maskname_short);
        mask = fmri_mask_image(combined_atlas,'noverbose');
        
        fprintf('\nShowing correlations in custom-made atlas/mask %s\n\n', maskname_short);

    elseif ischar(atlasname_glm)

        combined_atlas = load_atlas(atlasname_glm);
        
        [~,maskname_short] = fileparts(atlasname_glm);
        mask_string = sprintf('in atlas %s',atlasname_glm);
        mask = fmri_mask_image(combined_atlas,'noverbose');
        
        fprintf('\nShowing correlations in atlas/mask %s\n\n', maskname_short);

    else

         error('\ninvalid option "%s" defined in atlasname_glm variable, should be a keyword for load_atlas.m or a .mat file containing an atlas object, check docs"\n\n',atlasname_glm)

    end

else

    if exist('maskname_glm', 'var') && ~isempty(maskname_glm) && exist(maskname_glm, 'file')

        [~,maskname_short] = fileparts(maskname_glm);
        mask_string = sprintf('masked with %s', maskname_short);
        mask = fmri_mask_image(maskname_glm, 'noverbose'); 
        
        fprintf('\nShowing correlations in mask %s\n\n', maskname_short);

    else

        mask_string = sprintf('without masking');
        
        fprintf('\nShowing correlations without masking\n\n');

    end  

end 


%% LOAD NECESSARY VARIABLES IF NEEDED
% -------------------------------------------------------------------------

if ~exist('DSGN','var') || ~exist('DAT','var')
    
    load(fullfile(resultsdir,'image_names_and_setup.mat'));
    
end

if ~exist('DATA_OBJ','var') || ~exist('DATA_OBJsc','var')
    
    load(fullfile(resultsdir,'data_objects.mat'));
    load(fullfile(resultsdir,'data_objects_scaled.mat'));
    
end

if ~exist('DATA_OBJ_CON','var') || ~exist('DATA_OBJ_CONsc','var') || ~exist('DATA_OBJ_CONscc','var')
    
    load(fullfile(resultsdir,'contrast_data_objects.mat'));
    
end


%% PREP WORK
% -------------------------------------------------------------------------

switch mygroupnamefield
    
    case 'contrasts'

        kc = size(DAT.contrasts, 1);
        con_names = DAT.contrastnames;
       
        fprintf('\nCALCULATING CORRELATION MAPS ON FIRST LEVEL CONTRASTS\n\n');
        
    case 'conditions'
        
        kc = size(DAT.conditions, 2);
        con_names = DAT.conditions;
       
        fprintf('\nCALCULATING CORRELATION MAPS ON FIRST LEVEL CONDITIONS\n\n');
        
    otherwise
        
        error('\ninvalid option "%s" defined in mygroupnamefield variable, choose between "contrasts" and "conditions"\n\n',mygroupnamefield)

end


fprintf('\n\n');
printhdr('SCALING DATA IF REQUESTED IN OPTIONS');
fprintf('\n\n');

cat_obj = cell(1,kc);

for c = 1:kc
    
    switch mygroupnamefield
        
        case 'contrasts'
            
            switch myscaling_glm

                case 'raw'
                    if c ==1
                        fprintf('\nContrast calculated on raw (unscaled) condition images\n\n');
                        scaling_string = 'no_scaling';
                    end
                    cat_obj{c} = DATA_OBJ_CON{c};

                case 'scaled'
                    if c == 1
                        fprintf('\nContrast calculated on z-scored condition images\n\n');
                        scaling_string = 'scaling_z_score_conditions';
                    end
                    cat_obj{c} = DATA_OBJ_CONsc{c};

                case 'scaled_contrasts'
                    if c == 1
                        fprintf('\nl2norm scaled contrast images used\n\n');
                        scaling_string = 'scaling_l2norm_contrasts';
                    end
                    cat_obj{c} = DATA_OBJ_CONscc{c};

                otherwise
                    error('\nInvalid option "%s" defined in myscaling_glm variable in a2_set_default_options script, choose between "raw", "scaled", or "scaled_constrast" given option "%s" defined in mygroupnamefield variable\n\n', myscaling_glm, mygroupnamefield);

            end
            
        case 'conditions'
            
            switch myscaling_glm

                case 'raw'
                    if c == 1
                        fprintf('\nRaw (unscaled) condition images used\n\n');
                        scaling_string = 'no_scaling';
                    end
                    cat_obj{c} = DATA_OBJ{c};

                case 'scaled'
                    if c == 1
                        fprintf('\nZ-scored condition images used\n\n');
                        scaling_string = 'scaling_z_score_conditions';
                    end
                    cat_obj{c} = DATA_OBJsc{c};

                case 'scaled_contrasts'
                    error('\nInvalid combination of option "%s" defined in myscaling_glm_variable in a2_set_default_options script and option "%s" defined in mygroupnamefield variable, choose between "raw" and "scaled" options\n\n',myscaling_glm,mygroupnamefield);

                otherwise
                    error('\nInvalid option "%s" defined in myscaling_glm variable in a2_set_default_options script, choose between "raw",  and "scaled", given option "%s" defined in mygroupnamefield variable\n\n', myscaling_glm, mygroupnamefield);

            end
            
    end % switch mygroupnamefield - contrasts or conditions
    
    if exist('mask','var') && ~isempty(mask)
        if c == 1 % we only need to do this once
            % v1.3: resample only when the grids differ and re-binarize at >= 0.5;
            % apply_mask after a bare resample_space kept every partial voxel,
            % dilating the mask by a voxel. Without a mask, nothing is applied.
            mask = plugin_resample_mask_to_data(mask, cat_obj{c}, maskname_short);
        end
        cat_obj{c} = apply_mask(cat_obj{c},mask);
    end
    
end


%% CALCULATE CORRELATION MAPS
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('CALCULATING CORRELATION MAPS');
fprintf('\n\n');

% defaults for options an older a2 does not set
if ~exist('corr_type','var') || isempty(corr_type), corr_type = 'Pearson'; end
if ~exist('corr_level_corr','var') || isempty(corr_level_corr), corr_level_corr = 'group'; end
if ~exist('searchlight_radius_corr','var') || isempty(searchlight_radius_corr), searchlight_radius_corr = 4; end
if ~exist('q_threshold_corr','var') || isempty(q_threshold_corr), q_threshold_corr = 0.05; end

switch corr_level_corr
    case 'group'
        level_string = 'group-mean images';
    case 'within'
        level_string = sprintf('within subject, FDR q < %.2g across subjects', q_threshold_corr);
    otherwise
        error('\nInvalid option "%s" in corr_level_corr, choose between "group" and "within"\n\n', corr_level_corr);
end

fprintf('\n%s correlations, %s, sphere radius %d voxels\n\n', corr_type, level_string, searchlight_radius_corr);

pairs = nchoosek(1:kc, 2);
npairs = size(pairs, 1);

corr_maps = cell(1, npairs);
sl_size = cell(1, npairs);
corr_stats = cell(1, npairs);
con_title = cell(1, npairs);

for idx = 1:npairs

    j = pairs(idx, 1);
    k = pairs(idx, 2);

    [corr_maps{idx}, sl_size{idx}, corr_stats{idx}] = plugin_searchlight_correlation(cat_obj{j}, cat_obj{k}, ...
        'level', corr_level_corr, 'type', corr_type, 'radius', searchlight_radius_corr);
    corr_stats{idx} = rmfield(corr_stats{idx}, intersect(fieldnames(corr_stats{idx}), {'z_subj'}));   % per-subject maps: large, not saved
    con_title{idx} = [con_names{j} ' ' con_names{k}];

end

idx = npairs;


%% PLOT CORRELATION MAPS
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('PLOTTING CORRELATION MAPS');
fprintf('\n\n');

o2 = canlab_results_fmridisplay([], 'multirow', idx, 'overlay', 'mni_icbm152_t1_tal_nlin_sym_09a_brainonly.img');

n_voxels_sig = cell(1,idx);

for l = 1:idx
    
    if strcmp(corr_level_corr, 'within')
        fdr_map = threshold(corr_maps{l}, q_threshold_corr, 'fdr', 'noverbose');
        fdr_sig = fdr_map.sig;
    end
    corr_maps{l} = threshold(corr_maps{l},[r_threshold_corr Inf],'raw-between');   % v1.3: upper bound Inf, not 1 - 'raw-between' is strict, so r = 1 (identical images) was dropped
    if strcmp(corr_level_corr, 'within')
        corr_maps{l}.sig = corr_maps{l}.sig & fdr_sig;   % mean r above threshold AND FDR-significant across subjects
    end
    corr_maps{l}.image_labels = con_title{l};
    n_voxels_sig{l} = sum(corr_maps{l}.sig);
    fprintf('%s: %d voxels shown (r > %.2f%s)\n', con_title{l}, n_voxels_sig{l}, r_threshold_corr, local_ifelse_e1(strcmp(corr_level_corr,'within'), sprintf(', FDR q < %.2g', q_threshold_corr), ''));
    o2 = addblobs(o2, region(corr_maps{l}), 'wh_montages', (2*l)-1:2*l, 'colormap', 'maxcolor', [0.94 0.98 0.13], 'mincolor', [0.47 0.11 0.43], 'cmaprange', [r_threshold_corr 1]);
    o2 = title_montage(o2, 2*l, [con_title{l} ' r > ' num2str(r_threshold_corr) ' ' corr_level_corr ' ' mask_string ' ' scaling_string]);
    
end

h = findobj('Type','figure');

for f = 1:size(h,1)
    plugin_set_figure_size('fig', h(f));
end


%% SAVE RESULTS
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('SAVING CORRELATION RESULTS');
fprintf('\n\n');

savefilenamedata = fullfile(resultsdir, ['correlation_stats_and_maps_', mygroupnamefield, '_', scaling_string, '_', corr_level_corr, '_', results_suffix, '.mat']);
save(savefilenamedata, 'corr_maps', 'sl_size', 'n_voxels_sig', 'corr_stats', 'con_title', 'corr_type', 'corr_level_corr', 'searchlight_radius_corr', '-v7.3');
fprintf('\nSaved correlation_maps for %s\n', mygroupnamefield);

fprintf('\nFilename: %s\n', savefilenamedata);


%% LOCAL FUNCTIONS
% -------------------------------------------------------------------------

function out = local_ifelse_e1(cond, a, b)
if cond, out = a; else, out = b; end
end
