%% c2g_run_mediation_st.m
%
%
% *USAGE*
%
% This script runs multivariate mediation analysis (PDM) on a continuous
% outcome Y, on an fmri_data_st object created by
% prep_3f_create_st_object.m. That script should be run
% first, or this script will load the saved data object if it exists.
%
% Many of the options below get passed into CANlab's multivariateMediation
% function.
%
% Run this script headless from the Linux command line (the default), which
% publishes the html report and fails loudly if the script errors:
%
%   /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
%       -s <proj>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
%       <proj>_secondlevel_m<M>_s<N>_c2g_run_mediation_st
%
% Or, interactively from the Matlab terminal (use this when you want
% higher-resolution figures, or are debugging):
%
%   LaBGAScore_prov_publish('c2g_run_mediation_st', htmlsavedir)
%
% NOTE: publish() catches a script error into the html and returns normally, so
% a crashed run looks exactly like a successful one. Prefer the routes above,
% which read the report back and check for a caught error, over a bare
% publish('c2g_run_mediation_st','outputDir',htmlsavedir).
%
%
% *DOCUMENTATION*
%
% * PDM toolbox within CANlab's MediationToolbox on Github: https://github.com/canlab/MediationToolbox/tree/master/PDM_toolbox
%       - example script: https://github.com/canlab/MediationToolbox/blob/master/PDM_toolbox/Multivariate_Mediation_ExampleScript.m
%       - README referring to papers: https://github.com/canlab/MediationToolbox/blob/master/PDM_toolbox/README.md
% * an older script performing single-level rather than multilevel mediation, among other types of mediation analyses: https://github.com/labgas/proj-emosymp/blob/main/secondlevel/model_1_CANlab_classic_GLM/emosymp_m1_s6_mediation_NPS.m
%
%
% *OPTIONS*
%
% NOTE:
%       defaults are specified in a2_set_default_options for any given model,
%       but if you want to run the same model with different options, you can
%       make a copy of this script with a letter index (e.g. _s6a_) and
%       change the default options below
%
% _General options_
%
% * zscore_outcome_pdm       default false; true zscores behavioral outcome variable (fmri_dat.Y) prior to fitting models
%
% * maskname_pdm
%
%       * default use of sparse gray matter mask
%       * maskdir defined in a_set_up_paths_always_run_first script
%       * if you do not want to mask, change to []
%       * if you want to use a custom mask, put it in maskdir and change name here
%
% * myscaling_pdm            default 'raw'; 'raw', 'centerimages', 'zscoreimages', 'l2normimages', or 'zscorevoxels'
%
% * contrasts_pdm            which conditions form the treatment X, one row per analysis:
%                            {name, {condition names}, [X value per condition]}, e.g.
%                            {'infl 4 vs infl 2', {'infl_4','infl_2'}, [1 -1];
%                             'infl 2-3-4 linear', {'infl_2','infl_3','infl_4'}, [-1 0 1]}
%                            Condition names as in the trial table's condition column (exact match).
%                            Default []: derived from DAT.contrasts rows with exactly two non-zero
%                            weights of opposite sign whose DAT.conditions are trial conditions
%                            (X = sign of the weight); errors if none qualify (v3.0)
%
% _Statistics and results visualization options_
%
% * nPDM                     default 10; number of PDMs to retain, chances are very low that meaningful variance is explained by PDM # > 10
%
% * dobootstrap_pdm          default false; bootstrapping, does not take an awful lot of time in this case
%
%       * boot_n_pdm               default 5000; number of bootstrap samples, reduce number for quick results, increase to 10k for publication
%
% * k_threshold_pdm          extent threshold for bootstrapped FDR-corrected results
%
% * dosourcerecon_pdm        default false; source reconstruction/"structure coefficients", i.e. regressing each voxel's activity onto yhat - see Haufe et al NeuroImage 2014
%
% * dosavepdmstats           default true; saves all results as .mat files
%
% * save_figures_pdm         default false; true saves .svg files of all figures (slow, takes up space)
%
%
% *OPTIONS TO COPY FROM CORRESPONDING PREP_3f_ SCRIPT*
%
% _Mandatory option_
%
% * results_suffix           name added to results file by prep_3f script in case of multiple versions of model
%
% _Options to copy if specified in prep_3f script_
%
% * cons2exclude_dat_st      cell array of excluded condition names
% * behav_outcome_dat_st     outcome variable name
% * subj_identifier_dat_st   subject identifier variable name (objects from prep_3f < v4.0 only;
%                            v4.0 writes 'subject')
% * cond_identifier_dat_st   condition variable name (prep_3f < v4.0 only; v4.0 writes 'condition')
% * group_identifier_dat_st  group identifier variable name
%
%
% *NOTES*
%
% * features to implement upon next use/revision: single multi-row montages
%   for different PDMs per contrast, as in prep_3a etc
%
% -------------------------------------------------------------------------
%
% author: lukas.vanoudenhove@kuleuven.be
%
% date:   August, 2022
%
% -------------------------------------------------------------------------
%
% c2g_run_mediation_st.m         v3.2
%
% last modified: 2026/12/23
%
% v3.2  A figure is opened before each 'compact' montage. That layout draws
%       into the current figure, so the weight maps landed on the permutation
%       histogram, the ROC curve or the previous regioncenters figure, in
%       interactive and headless runs alike.
% v3.1  The object is always reloaded from disk (it is changed in place).
%       Montages and region tables are skipped, with a message, when a
%       component has no FDR-surviving regions (montage([]) crashed).
% v3.0  Renamed from c2g_run_multivariate_mediation_single_trial (43
%       characters; a study copy's name must stay within MATLAB's 63).
%       DEFECT FIXED: v2.1 coded the treatment X within each condition's
%       block (max -> 1, then min -> -1 on a constant block), so X was -1 for
%       every trial and the PDMs were estimated with a constant treatment.
%       PDM results from v2.1 are not interpretable and need rerunning.
%       Now X comes from contrasts_pdm (or the sign of the DAT.contrasts
%       weights), conditions are matched exactly (v2.1: contains()), and
%       contrasts that cannot form a treatment are skipped with a message.
%       Y is fmri_dat.Y (v2.1: the metadata column behav_outcome_dat_st).
%       Reads prep_3f v4.0 objects ('subject'/'condition' columns). Mask
%       resampled with plugin_resample_mask_to_data (v2.1 binarized, then
%       interpolated, then applied: edge voxels kept at partial values).
%       nPDM2retain falls back to nPDM when |ab| has no local maximum.
%       Fixed: unmasked runs referenced maskname_short in the PDM file name;
%       the source-reconstruction file check tested only its first line.
%       Region labels use atlasname_glm if set (was hardcoded canlab2023).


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

% NOTE: CHANGE THIS TO THE MODEL-SPECIFIC VERSION OF THIS SCRIPT
% NOTE: THIS WILL ALSO AUTOMATICALLY CALL A2_SET_DEFAULT_OPTIONS

% COPY MANDATORY OPTION FROM CORRESPONDING PREP_3f_ SCRIPT IF

results_suffix = ''; % suffix of your choice added to .mat file with saved results

% COPY OPTIONS FROM CORRESPONDING PREP_3f_ SCRIPT

% cons2exclude_dat_st = {}; % cell array of condition names to exclude, separated by commas (or blanks)
% behav_outcome_dat_st = 'rating'; % name of outcome variable in DAT.BEHAVIOR.behavioral_data_table_st
% subj_identifier_dat_st = 'participant_id'; % name of subject identifier variable in same table
% group_identifier_dat_st = 'group'; % name of group identifier variable in same table; leave commented out if you don't have groups

% SET CUSTOM OPTIONS FOR CURRENT SCRIPT
 
% See documentation above and a2_set_default_options.m for list of options

% NOTE: the latter two option categories only need to be specified if you want to run a second version of your model 
% with different options than the defaults you set in your model-specific version of a2_set_default_options.m


%% LOAD FMRI_DATA_ST OBJECT AND OTHER NECESSARY VARIABLES IF NEEDED
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('LOADING DATA');
fprintf('\n\n');

if ~exist('DSGN','var') || ~exist('DAT','var')

    load(fullfile(resultsdir,'image_names_and_setup.mat'));

    if ~isfield(DAT,'BEHAVIOR')
        fprintf('\n');
        error('Behavioral data not yet added to DAT structure - run prep_1b script first')
    end

end

% Always reload (v3.1): the sections below change fmri_dat in place (mask,
% scaling, z-scored Y), and c2f changes it too, so an object left in the
% workspace by an earlier run may already be modified.
clear fmri_dat

if ~isempty(cons2exclude_dat_st)
    load(fullfile(resultsdir, ['single_trial_fmri_data_st_object_', behav_outcome_dat_st, '_exclude_cond_', char([cons2exclude_dat_st{:}]), '_', results_suffix, '.mat']));
else
    load(fullfile(resultsdir, ['single_trial_fmri_data_st_object_', behav_outcome_dat_st, '_', results_suffix, '.mat']));
end


%% DEFINE SUBJECT AND CONDITION IDENTIFIERS
% -------------------------------------------------------------------------

% prep_3f v4.0 writes 'subject' and 'condition'; older objects carry the
% phenotype file's identifier and the events' trial_type column.
md_vars = fmri_dat.metadata_table.Properties.VariableNames;
if ismember('subject', md_vars), subj_col_pdm = 'subject'; else, subj_col_pdm = subj_identifier_dat_st; end
if ismember('condition', md_vars), cond_col_pdm = 'condition'; else, cond_col_pdm = cond_identifier_dat_st; end
clear md_vars

subject_id = fmri_dat.metadata_table.(subj_col_pdm);
if iscategorical(subject_id) || isstring(subject_id), subject_id = cellstr(subject_id); end
[uniq_subject_id, ~, subject_id] = unique(subject_id,'stable');
fmri_dat.metadata_table.subject_id = subject_id;
n_subj = size(uniq_subject_id,1);

trial_cond = fmri_dat.metadata_table.(cond_col_pdm);
if iscategorical(trial_cond) || isstring(trial_cond), trial_cond = cellstr(trial_cond); end
uniq_trial_cond = unique(trial_cond, 'stable');

% TREATMENT DEFINITIONS (v3.0): {name, {conditions}, [X values]} per row
if ~exist('contrasts_pdm','var') || isempty(contrasts_pdm)
    contrasts_pdm = cell(0, 3);
    for cont = 1:size(DAT.contrasts, 1)
        w = DAT.contrasts(cont, :);
        nz = find(w ~= 0);
        if numel(nz) == 2 && prod(sign(w(nz))) < 0 && all(ismember(DAT.conditions(nz), uniq_trial_cond))
            contrasts_pdm(end+1, :) = {DAT.contrastnames{cont}, DAT.conditions(nz), sign(w(nz))}; %#ok<SAGROW>
        else
            fprintf('Contrast %s skipped: needs exactly two trial conditions with opposite weights\n', DAT.contrastnames{cont});
        end
    end
    clear cont w nz
end
if isempty(contrasts_pdm)
    error(['\nNo treatment X could be formed: set contrasts_pdm, e.g.\n' ...
        '  contrasts_pdm = {''cond A vs cond B'', {''condA'',''condB''}, [1 -1]};\n' ...
        'with condition names from the trial table column ''%s'': %s\n'], cond_col_pdm, strjoin(uniq_trial_cond', ', '));
end
for cont = 1:size(contrasts_pdm, 1)
    missing_cond = setdiff(contrasts_pdm{cont, 2}, uniq_trial_cond);
    if ~isempty(missing_cond)
        error('\ncontrasts_pdm row %d (%s): no trials of condition(s) %s\n', cont, contrasts_pdm{cont, 1}, strjoin(missing_cond, ', '));
    end
    if numel(contrasts_pdm{cont, 2}) ~= numel(contrasts_pdm{cont, 3}) || numel(unique(contrasts_pdm{cont, 3})) < 2
        error('\ncontrasts_pdm row %d (%s): one X value per condition, at least two distinct\n', cont, contrasts_pdm{cont, 1});
    end
end
contrastnames2include = contrasts_pdm(:, 1)';
fprintf('\nTreatments X:\n');
for cont = 1:size(contrasts_pdm, 1)
    fprintf('  %s: %s\n', contrasts_pdm{cont, 1}, strjoin(cellfun(@(c, x) sprintf('%s = %g', c, x), ...
        contrasts_pdm{cont, 2}, num2cell(contrasts_pdm{cont, 3}), 'UniformOutput', false), ', '));
end
clear cont missing_cond


%% CREATE DIRECTORY STRUCTURE TO WRITE RESULTS
% -------------------------------------------------------------------------

mediationresultsdir = fullfile(resultsdir,'mediation_analysis');
pdmmediationresultsdir = fullfile(mediationresultsdir,'pdm');

if ~exist(mediationresultsdir,'dir')
    mkdir(mediationresultsdir);
    mkdir(pdmmediationresultsdir);
end

%% SCALE AND/OR MASK IMAGES AND BEHAVIORAL OUTCOME ACCORDING TO OPTIONS
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('MASKING AND SCALING IMAGES IF REQUESTED IN OPTIONS');
fprintf('\n\n');

% MASKING IMAGES
%---------------

if exist('maskname_pdm','var') && ~isempty(maskname_pdm) && exist(maskname_pdm, 'file')

    [~,maskname_short] = fileparts(maskname_pdm);
        if contains(maskname_short,'nii')
            [~,maskname_short] = fileparts(maskname_short);
        end
    mask_string = sprintf('masked with %s', maskname_short);

    pdmmask = fmri_mask_image(maskname_pdm, 'noverbose');
    pdmmask = plugin_resample_mask_to_data(pdmmask, fmri_dat, maskname_short); % binary after resampling (v3.0)
    fmri_dat = fmri_dat.apply_mask(pdmmask);
    fmri_dat.mask_descrip = maskname_pdm;
    
    fprintf('\nMasking data with %s\n\n',maskname_short);

else

    mask_string = sprintf('unmasked');
    fprintf('\nNo mask found; using full original image data\n\n');
    

end % if loop mask


% SCALING IMAGES
%---------------

switch myscaling_pdm

    case 'raw'

        fprintf('\nNo scaling of input images\n\n');

    case 'centerimages'

        fmri_dat = fmri_dat.rescale('centerimages'); 
        fprintf('\nCentering input images\n\n');

    case 'l2normimages'

        fmri_dat = fmri_dat.rescale('l2norm_images');
        fprintf('\nNormalizing input images by l2norm\n\n');

    case 'zscoreimages'

        fmri_dat = fmri_dat.rescale('zscoreimages');
        fprintf('\nZ-scoring input images\n\n');

    case 'zscorevoxels'

        fmri_dat = fmri_dat.rescale('zscorevoxels');
        fprintf('\nZ-scoring voxels across input images\n\n');

    otherwise 

        error('\ninvalid scaling option %s specified in myscaling_pdm variable defined in a2_set_default_options script, please correct\n\n', myscaling_pdm)

end % switch scaling
   

% ZSCORE BEHAVIORAL OUTCOME
%--------------------------

% NOTE: useful for more interpretable values of prediction MSE

if zscore_outcome_pdm

    fmri_dat.Y = zscore(fmri_dat.Y);
    fprintf('\nZ-scoring outcome fmri_dat.Y across subjects\n\n');

end


%% DATA VISUALISATION PRIOR TO MODEL BUILDING
% -------------------------------------------------------------------------

fprintf('\n\n');
printhdr('PLOTTING DATA');
fprintf('\n\n');

% BETA IMAGES
%------------

h1=figure;

    for sub = 1:n_subj
        subj_idx = sub == subject_id;
        this_subj_dat = fmri_dat.dat(:,subj_idx);
        q(sub,:) = quantile(this_subj_dat(:),[0.025,0.5,0.975]);
        mu = mean(mean(this_subj_dat(:)));
        sd = std(this_subj_dat(:));
        h1 = plot([mu-sd, mu+sd],[sub,sub],'-');
        hold on;
        h2 = plot(mu,sub,'o');
        h2.Color = h1.Color;
    end

box off
title('Distribution of beta weights');
xlabel('\beta');
ylabel('Subject');
hold off

p = get(gcf,'Position');
plugin_set_figure_size('width', 6, 'height', 12);   % portrait, was 1024x2048 px
drawnow, snapnow;

clear sub

% BEHAVIORAL OUTCOME
%-------------------

% OVER SUBJECTS

b1=figure;
hold off;
b1=histogram(fmri_dat.Y);
box off
title(['Histogram of single trial ' behav_outcome_dat_st]);
xlabel(behav_outcome_dat_st);
ylabel('n(observations)');
plugin_set_figure_size;
drawnow, snapnow;

% PER SUBJECT

b2=figure;

    for sub = 1:n_subj
        this_idx_Y = find(sub == subject_id);
        this_Y = fmri_dat.Y(this_idx_Y);

        subplot(ceil(sqrt(n_subj)), ceil(n_subj/ceil(sqrt(n_subj))), sub);
        hold off
        b2 = histogram(this_Y);
        box off
        title(uniq_subject_id{sub});
        xlabel(behav_outcome_dat_st);
        ylabel('n(obs)');
    end

plugin_set_figure_size;
drawnow, snapnow;

clear sub

        
%% SET UP AND RUN MULTIVARIATE MEDIATION
% -------------------------------------------------------------------------

X_source = cell(1,size(contrastnames2include,2));
Xz_source = cell(1,size(contrastnames2include,2));

for cont = 1:size(contrastnames2include,2)
    
    fprintf('\n\n');
    printhdr(['CONTRAST #', num2str(cont), ': ',upper(contrastnames2include{cont})]);
    fprintf('\n\n');
    
    % SET UP
    %-------
    
    condsincontrast = contrasts_pdm{cont, 2};
    xvalsincontrast = contrasts_pdm{cont, 3};
    
    contrastpdmmediationresultsdir = fullfile(pdmmediationresultsdir,contrastnames2include{1,cont});
    
    if ~exist(contrastpdmmediationresultsdir,'dir')
        mkdir(contrastpdmmediationresultsdir);
    end
    
    behavcontrastpdmmediationresultsdir = fullfile(contrastpdmmediationresultsdir,behav_outcome_dat_st);
    
    if ~exist(behavcontrastpdmmediationresultsdir,'dir')
        mkdir(behavcontrastpdmmediationresultsdir);
    end
    
    if isempty(dir(fullfile(behavcontrastpdmmediationresultsdir,'PDM_*'))) || isempty(dir(fullfile(behavcontrastpdmmediationresultsdir,'data_objects_*')))
        
        fprintf('\n\n');
        printhdr('Creating data objects');
        fprintf('\n\n');
        
        Y = cell(1,n_subj);
        X = cell(1,n_subj);
        M = cell(1,n_subj);
        
        for sub = 1:n_subj
            
            idx_sub = fmri_dat.metadata_table.subject_id == sub;
            
            fmri_dat_sub = get_wh_image(fmri_dat,idx_sub);
            
            Y_temp = cell(1,size(condsincontrast,2));
            X_temp = cell(1,size(condsincontrast,2));
            M_temp = cell(1,size(condsincontrast,2));
            
            for con = 1:size(condsincontrast,2)
                idx_con = strcmp(cellstr(fmri_dat_sub.metadata_table.(cond_col_pdm)), condsincontrast{con});
                fmri_dat_sub_con = get_wh_image(fmri_dat_sub,idx_con);
                Y_temp{con} = fmri_dat_sub_con.Y(:);
                X_temp{con} = repmat(xvalsincontrast(con), sum(idx_con), 1);   % v3.0: X from contrasts_pdm
                M_temp{con} = fmri_dat_sub_con.dat;
            end
            
            clear idx_con
            
            Y{sub} = cat(1,Y_temp{:});
            if numel(unique(cat(1,X_temp{:}))) < 2
                warning('%s has trials of only one level of X for %s', uniq_subject_id{sub}, contrastnames2include{cont});
            end
            X{sub} = cat(1,X_temp{:});
            M{sub} = cat(2,M_temp{:});
            
        end % for loop subjects
        
        if dosavepdmstats
            
            fprintf('\n\n');
            printhdr('Saving data objects');
            fprintf('\n\n');
        
            if exist('maskname_short', 'var')
                savefilename_data = fullfile(behavcontrastpdmmediationresultsdir, ['data_objects_', myscaling_pdm, '_', maskname_short, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);

            else
                savefilename_data = fullfile(behavcontrastpdmmediationresultsdir, ['data_objects_', myscaling_pdm, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);

            end
                
            save(savefilename_data,'Y','X','M','-v7.3');
            
        end % if dosavepdmstats
        
    % RUN MULTIVARIATE MEDIATION
    % --------------------------
    
        fprintf('\n\n');
        printhdr('Calculating full PDM path coefficients');
        fprintf('\n\n');

        pdm = multivariateMediation(X,Y,M,'nPDM',nPDM,'plots'); 
        plugin_set_figure_size;
        drawnow,snapnow;
        
        pdmfull = pdm;
        
        pathcoeffs = [pdmfull.Theta{:}];
        absabpaths = abs(pathcoeffs(5,:));
        idx_localmax = islocalmax(diff(absabpaths));
        first_localmax = find(idx_localmax, 1);
        if isempty(first_localmax)
            nPDM2retain = nPDM;   % v3.0: |ab| has no local maximum
            fprintf('|ab| path coefficients have no local maximum; retaining all %d PDMs\n', nPDM);
        else
            nPDM2retain = first_localmax;
        end
        
        fprintf('\n\n');
        printhdr('Path coefficients for PDMs to retain');
        fprintf('\n\n');
        
        pdm = multivariateMediation(pdm,'nPDM',nPDM2retain);
        
        if dosavepdmstats
            
            fprintf('\n\n');
            printhdr('Saving PDM results');
            fprintf('\n\n');
        
            if exist('maskname_short', 'var')
                savefilename_pdm = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_results_', myscaling_pdm, '_', maskname_short, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);
                
            else
                savefilename_pdm = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_results_', myscaling_pdm, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);

            end
            
            if dobootstrap_pdm
                
                fprintf('\n\n');
                printhdr('Bootstrapping path coefficients for PDMs to retain');
                fprintf('\n\n');
                
                pdm = multivariateMediation(pdm, 'noPDMestimation','bootPDM',1:nPDM2retain,'bootjPDM','Bsamp',boot_n_pdm,'save2file',savefilename_pdm); 
                
            else
                pdm = multivariateMediation(pdm, 'noPDMestimation','save2file',savefilename_pdm); 
                    
            end
                
            save(savefilename_pdm,'pdmfull','pdm','-v7.3');
            
        else
            
            if dobootstrap_pdm
                
                fprintf('\n\n');
                printhdr('Bootstrapping path coefficients for PDMs to retain');
                fprintf('\n\n');
                
                pdm = multivariateMediation(pdm,'noPDMestimation','bootPDM',1:nPDM2retain,'bootjPDM','Bsamp',boot_n_pdm); 
                
            end
            
        end % if dosavepdmstats
        
    else
        
        fprintf('\n\n');
        printhdr('Loading data objects & PDM results');
        fprintf('\n\n');
        
        if exist('maskname_short', 'var')
            loadfilename_data = fullfile(behavcontrastpdmmediationresultsdir, ['data_objects_', myscaling_pdm, '_', maskname_short, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);
            loadfilename_pdm = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_results_', myscaling_pdm, '_', maskname_short, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);

        else
            loadfilename_data = fullfile(behavcontrastpdmmediationresultsdir, ['data_objects_', myscaling_pdm, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);
            loadfilename_pdm = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_results_', myscaling_pdm, '_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);
                            
        end
        
        load(loadfilename_data);
        load(loadfilename_pdm);
          
    end % if results files not yet available
    
    
    % PLOT MONTAGE OF UNTHRESHOLDED PDM RESULTS
    % ------------------------------------------
    
    fprintf('\n\n');
    printhdr('Visualizing unthresholded PDM results');
    fprintf('\n\n');
    
    if exist('nPDM2retain','var')
        
        nPDMretained = size(pdm.Wfull,2);
    
        if nPDM2retain ~= nPDMretained
            error('\nmismatch between nPDM2retain %d and number of components in pdm.Wfull %d, please check before proceeding\n\n', nPDM2retain, nPDMretained);
        end
        
    end
    
    % NOTE: the above is a safety check against a bug in previous version,
    % which should now be solved
    
    whmontage = 5;
    
    dat_unt = cell(1,size(pdm.Wfull,2));
    reg_unt = cell(1,size(pdm.Wfull,2));
    
    for comp = 1:size(pdm.Wfull,2)

        fprintf ('\nSHOWING UNTHRESHOLDED PDM RESULTS, CONTRAST: %s, PDM #%s, %s, SCALING: %s\n\n', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);

        dat_unt{comp} = fmri_dat;
        dat_unt{comp}.dat = pdm.Wfull{comp};
        
        reg_unt{comp} = region(dat_unt{comp});

        figure;   % compact montage draws into gcf: without this it lands on the previous figure
        o2 = montage(reg_unt{comp}, 'colormap', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
        o2 = legend(o2);
        o2 = title_montage(o2, whmontage, [contrastnames2include{cont} ' unthresholded PDM #' num2str(comp), ' ', mask_string, ' ', myscaling_pdm]);

        figtitle = sprintf('%s_unthresholded_montage_PDM#%s_%s_%s', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
        set(gcf, 'Tag', figtitle); plugin_set_figure_size;
        drawnow, snapnow;
            if save_figures_pdm
                plugin_save_figure;
            end
        clear o2, clear figtitle
        
    end
      
    % SOURCE RECONSTRUCTION IF REQUESTED
    % ----------------------------------
    
    if dosourcerecon_pdm
        
        % NOTE: code from emosymp_m1_s6_mediation_NPS.m, checked by Bogdan & Martin
        % "source reconstruction is thus no more than a covariance map which
        % shows how much each voxel covaries with model prediction across images" - Bogdan
        % ref Haufe et al, NeuroImage 2014
        
        fprintf('\n\n');
        printhdr('Calculating source reconstruction maps');
        fprintf('\n\n');
        
        if exist('maskname_short', 'var')
            source_recon_file = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_source_recon_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', maskname_short, '_', results_suffix, '.mat']);
        else
            source_recon_file = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_source_recon_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);
        end
        if ~exist(source_recon_file, 'file')
            
            source_obj_cont = cell(1,size(pdm.Wfull,2));
    
            for comp = 1:size(pdm.Wfull,2)

                fmri_dat_cont = fmri_dat;

                idx_con = ismember(cellstr(fmri_dat_cont.metadata_table.(cond_col_pdm)), condsincontrast);
                fmri_dat_cont = get_wh_image(fmri_dat_cont,idx_con); % may need to be transposed

                X_source{cont} = fmri_dat_cont;
                Xz_source{cont} = rescale(X_source{cont},'centervoxels');
                M_source{cont,comp} = pdm.Wfull{1,comp};
                P_source{cont,comp} = M_source{cont,comp}'*Xz_source{cont}.dat;
                source{cont,comp} = (P_source{cont,comp}*Xz_source{cont}.dat');
                source{cont,comp} = source{cont,comp}'./(size(P_source{cont,comp},2)-1);
                source_obj{cont,comp} = fmri_dat;
                source_obj{cont,comp}.dat = source{cont,comp};
                source_obj{cont,comp}.image_names = 'source reconstruction images';
                source_obj{cont,comp}.fullpath = '';
                source_obj{cont,comp}.history = {['source reconstructed from single trial beta images and pdm_',num2str(comp)]};
                source_obj_cont{comp} = source_obj{cont,comp};

            end % for loop over pdm components

            if dosavepdmstats
                
                fprintf('\n\n');
                printhdr('Saving source reconstruction results');
                fprintf('\n\n');

                if exist('maskname_short', 'var')
                    savefilename_source_recon = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_source_recon_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', maskname_short, '_', results_suffix, '.mat']);

                else
                    savefilename_source_recon = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_source_recon_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);

                end

                save(savefilename_source_recon,'source_obj_cont','-v7.3');

            end % if loop savepdmstats
            
        else
            
            if exist('maskname_short', 'var')
                loadfilename_source_recon = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_source_recon_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', maskname_short, '_', results_suffix, '.mat']);

            else
                loadfilename_source_recon = fullfile(behavcontrastpdmmediationresultsdir, ['PDM_source_recon_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);

            end

            load(loadfilename_source_recon);
            
        end % if results files already exist
    
    % PLOT MONTAGE OF UNTHRESHOLDED SOURCE RECONSTRUCTION RESULTS
    % -----------------------------------------------------------
    
        fprintf('\n\n');
        printhdr('Visualizing unthresholded source reconstruction results');
        fprintf('\n\n');
        
        reg_sc = cell(1,size(pdm.Wfull,2));

        for comp = 1:size(pdm.Wfull,2)

            fprintf ('\nSHOWING UNTHRESHOLDED SOURCE RECONSTRUCTION RESULTS, CONTRAST: %s, PDM #%s, %s, SCALING: %s\n\n', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);

            reg_sc{comp} = region(source_obj_cont{comp});

            figure;   % compact montage draws into gcf: without this it lands on the previous figure
            o2 = montage(reg_sc{comp}, 'colormap', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
            o2 = legend(o2);
            o2 = title_montage(o2, whmontage, [contrastnames2include{cont} ' source reconstruction unthresholded PDM #' num2str(comp), ' ', mask_string, ' ', myscaling_pdm]);

            figtitle = sprintf('%s_unthresholded_montage_source_reconstruction_PDM#%s_%s_%s', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
            set(gcf, 'Tag', figtitle); plugin_set_figure_size;
            drawnow, snapnow;
                if save_figures_pdm
                    plugin_save_figure;
                end
            clear o2, clear figtitle

        end
    
    end % if loop source reconstruction
    
    
    % PLOT MONTAGES OF THRESHOLDED RESULTS IF BOOTSTRAPPED
    % ----------------------------------------------------
    
    if dobootstrap_pdm
        
        fprintf('\n\n');
        printhdr('Visualizing thresholded PDM results after bootstrapping');
        fprintf('\n\n');
    
        % FDR-CORRECTED

        fprintf ('\nSHOWING FDR-CORRECTED PDM RESULTS, CONTRAST: %s, PDM #%s, %s, SCALING: %s\n\n', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
        
        dat_fdr = cell(1,size(pdm.Wfull,2));
        reg_fdr = cell(1,size(pdm.Wfull,2));
        reg_pos_fdr = cell(1,size(pdm.Wfull,2));
        reg_neg_fdr = cell(1,size(pdm.Wfull,2));
        reg_all_fdr = cell(1,size(pdm.Wfull,2));
        results_table_fdr = cell(1,size(pdm.Wfull,2));

        for comp = 1:size(pdm.Wfull,2)

            dat_fdr{comp} = dat_unt{comp};
            dat_fdr{comp}.dat = pdm.Wfull{comp}.*(pdm.boot.p{comp}<pdm.pThreshold(comp));
            reg_fdr{comp} = region(dat_fdr{comp});

            % Results table

            fprintf ('\nTable bootstrapped PDM results, contrast: %s, PDM #%s, %s, SCALING: %s\n\n', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
            fprintf('FDR q < .05 = p < %3.8f\n', pdm.pThreshold(comp));

            if exist('atlasname_glm', 'var') && ~isempty(atlasname_glm), atlas = load_atlas(atlasname_glm); else, atlas = load_atlas('canlab2023'); end
            [reg_fdr{comp}, ~, ~ ] = autolabel_regions_using_atlas(reg_fdr{comp},atlas);
            [reg_pos_fdr{comp},reg_neg_fdr{comp},results_table_fdr{comp}] = table(reg_fdr{comp},'k',k_threshold_pdm);
            reg_all_fdr{comp} = [reg_pos_fdr{comp},reg_neg_fdr{comp}];

            fprintf('\n\n');

            % Montage

            fprintf ('\nMontage bootstrapped PDM results, contrast: %s, PDM #%s, %s, SCALING: %s\n\n', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
            fprintf('FDR q < .05 = p < %3.8f\n', pdm.pThreshold(comp));

            % an empty region array would dispatch montage() to MATLAB's image montage
            if isempty(reg_all_fdr{comp})
                fprintf('no regions of %d voxels or more at FDR q < .05: montage skipped\n', k_threshold_pdm);
            else
            figure;   % compact montage draws into gcf: without this it lands on the previous figure
            o2 = montage(reg_all_fdr{comp}, 'colormap', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]});
            o2 = legend(o2);
            o2 = title_montage(o2, whmontage, [contrastnames2include{cont} ' FDR-corrected PDM # ' num2str(comp), ' ', mask_string, ' ', myscaling_pdm]);

            figtitle = sprintf('%s_FDR_montage_PDM#%s_%s_%s', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
            set(gcf, 'Tag', figtitle); plugin_set_figure_size;
            drawnow, snapnow;
                if save_figures_pdm
                    plugin_save_figure;
                end
            clear o2, clear figtitle
            end

            % Regioncenters

            fprintf ('\nRegioncenters bootstrapped PDM results, contrast: %s, PDM #%s, %s, SCALING: %s\n\n', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
            fprintf('FDR q < .05 = p < %3.8f\n', pdm.pThreshold(comp));

                % Positive weights

                % regioncenters puts one titled panel per region on a single figure, which
                % stops being readable - and stops being quick - once there are many.
                if ~exist('max_regioncenters_montage','var') || isempty(max_regioncenters_montage), max_regioncenters_montage = 21; end

                if ~isempty(reg_pos_fdr{comp}) && numel(reg_pos_fdr{comp}) < max_regioncenters_montage

                o2 = montage(reg_pos_fdr{comp}, 'colormap', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]},'regioncenters');

                figtitle = sprintf('%s_FDR_montage_positive_PDM#%s_%s_%s', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
                set(gcf, 'Tag', figtitle); plugin_set_figure_size;
                drawnow, snapnow;
                    if save_figures_pdm
                        plugin_save_figure;
                    end
                clear o2, clear figtitle

                else

                    if isempty(reg_pos_fdr{comp}), fprintf('\nregioncenters montage skipped: no regions\n\n'); else, fprintf('\nregioncenters montage skipped: %d regions, at or above the display limit of %d\n\n', numel(reg_pos_fdr{comp}), max_regioncenters_montage); end

                end

                % Negative weights

                % regioncenters puts one titled panel per region on a single figure, which
                % stops being readable - and stops being quick - once there are many.
                if ~exist('max_regioncenters_montage','var') || isempty(max_regioncenters_montage), max_regioncenters_montage = 21; end

                if ~isempty(reg_neg_fdr{comp}) && numel(reg_neg_fdr{comp}) < max_regioncenters_montage

                o2 = montage(reg_neg_fdr{comp}, 'colormap', 'splitcolor',{[.1 .8 .8] [.1 .1 .8] [.9 .4 0] [1 1 0]},'regioncenters');

                figtitle = sprintf('%s_FDR_montage_negative_PDM#%s_%s_%s', contrastnames2include{cont}, num2str(comp), mask_string, myscaling_pdm);
                set(gcf, 'Tag', figtitle); plugin_set_figure_size;
                drawnow, snapnow;
                    if save_figures_pdm
                        plugin_save_figure;
                    end
                clear o2, clear figtitle

                else

                    if isempty(reg_neg_fdr{comp}), fprintf('\nregioncenters montage skipped: no regions\n\n'); else, fprintf('\nregioncenters montage skipped: %d regions, at or above the display limit of %d\n\n', numel(reg_neg_fdr{comp}), max_regioncenters_montage); end

                end

        end % for loop components visualization FDR thresholded results
        
        % UNCORRECTED
        
        % not yet implemented, neither is visualization of joint PDM - both of less interest
        
        % SAVE REGIONS AND TABLES IF REQUESTED
        
        if dosavepdmstats
        
            if exist('maskname_short', 'var')
                savefilename_regions = fullfile(behavcontrastpdmmediationresultsdir, ['region_objects_tables_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', maskname_short, '_', results_suffix, '.mat']);

            else
                savefilename_regions = fullfile(behavcontrastpdmmediationresultsdir, ['region_objects_tables_', behav_outcome_dat_st, '_', contrastnames2include{cont}, '_', results_suffix, '.mat']);

            end
            
            fprintf('\n\n');
            printhdr('Saving regions objects and tables');
            fprintf('\n\n');
            
            disp('dat_fdr, etc.  : cell array of thresholded data objects at FDR threshold');
            disp('dat_unc, etc.  : cell array of thresholded data objects at uncorrected threshold');
            disp('In cell arrays of data objects, dat_*{i}.dat contains thresholded data for the i-th pdm');
            disp('reg_fdr, etc.  : cell array of labeled region objects at FDR threshold');
            disp('reg_unc, etc.  : cell array labeled region objects at uncorrected threshold');
            disp('reg_all_fdr, etc.  : cell array of labeled region objects at FDR threshold and extent threshold');
            disp('reg_all_unc, etc.  : cell array labeled region objects at uncorrected threshold and extent threshold');
            disp('In cell arrays of region objects, region_obj{i}(j).dat contains extracted data for the i-th pdm and j-th significant region, averaged over voxels');
            disp('reg_all_x is used to plot montages of all regions');
            disp('Use these data in plots, secondary analyses, or to run mediation.m within individual regions');
            disp('reg_pos/neg_fdr, etc.  : cell array of region objects at FDR threshold, split for positive and negative, and thresholded at extent threshold');
            disp('reg_pos/neg_unc, etc.  : cell array of region objects at FDR threshold, split for positive and negative, and thresholded at extent threshold');
            disp('These data are used to plot montages of individual regions');
            disp('results_table_fdr, etc.  : cell array of tables at FDR threshold');
            disp('results_table_unc, etc.  : cell array of tables at uncorrected threshold');
            disp('Use these data to write tables to excel etc');
            fprintf('\n\n');
                
            save(savefilename_regions, 'dat_*', 'reg_*', 'results_table*'); 
            
        end % if dosavepdmstats
        
    end % if loop bootstrap
    
    
end % for loop contrasts
            