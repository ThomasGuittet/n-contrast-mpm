function mpm_Ncontrasts(contrasts, b1map, outdir, threshold, r2sfamethod, b1scaling)
% Compute T1, PD and R2* from any number of flip angle acquisitions, and
% MTsat from MT-weighted acquisitions
%
% Reads metadata from sidecar json files
%
% Requires SPM and the hMRI toolbox
%
% Data must have been registered and resliced to the same space outside this script!
%
% contrasts:   a cell array of string arrays giving paths to data, e.g.
%     contrasts = {["PDw_e1.nii", "PDw_e2.nii", "PDw_e3.nii"],
%                  ["T1w_e1.nii", "T1w_e2.nii", "T1w_e3.nii"],
%                  ["ern_e1.nii", "ern_e2.nii", "ern_e3.nii"]};
% outdir:      output directory
% b1map:       path(s) of B1map resliced to MPM space; can be one per contrast
%              or just one. Must be a character array.
% threshold:   threshold to mask low intensity data for T1 map calculation. Default: 0.
% r2sfamethod: method to account for flip-angle dependence of R2* estimation
%              ('none' or 'linear'). Default: 'none'.
% b1scaling:   multiplier to convert input B1 map into the ratio
%              (actual flip angle)/(nominal flip angle). Default: 0.01 (units of percent).
%
% MT-weighted contrasts:
%   A contrast is MT-weighted if "MTState" is true in its (BIDS) json files.
%   Without this field (e.g. hMRI-style json), it is not considered as MT-weighted.
%   - They are included in the R2* fit, so that they can be extrapolated to
%     TE=0, but not in the T1/PD fit. R2* of MT-weighted data is not
%     necessarily identical to that of the other contrasts, so this may bias R2*.
%   - MTsat is computed from them with hmri_calc_MTsat, using the A and R1
%     fitted from the other contrasts (at least two are needed) and the B1 map.
%     It is written to MTsatmap.nii (MTsatmap_con-N.nii if there are several
%     MT-weighted contrasts) in percent units. No residual B1 correction of
%     MTsat is applied.
%   - r2sfamethod 'linear' cannot be used with them.

Vref = spm_vol(char(contrasts{1}(1)));
Vref = Vref(1); % in case the first file is 4D

% ensure there is a B1 map for each contrast
if (ischar(b1map) && size(b1map,1)==1) || isscalar(b1map)
    b1map = repmat(b1map,length(contrasts),1);
end

if ~exist('threshold','var') || isempty(threshold)
    threshold = 0;
end

if ~exist('r2sfamethod','var') || isempty(r2sfamethod)
    r2sfamethod = 'none';
end

if ~exist('b1scaling','var') || isempty(b1scaling)
    b1scaling = 0.01;
end

%% Get files
% Extract metadata
doR2star = false;
for c = length(contrasts):-1:1 % allocate backwards to get rid of matlab warnings about needing preallocation
    currentFiles = contrasts{c}(:);
    nFiles = length(currentFiles);
    V{c} = spm_vol(cellstr(currentFiles));
    V{c} = cat(1,V{c}{:});
    nEchoes = length(V{c});
    weightedData(c).TE = [];
    weightedData(c).TR = [];
    fa = [];
    mtState = false(1,nFiles);
    for fIdx = nFiles:-1:1
        imageFile = currentFiles(fIdx);
        fid = fopen(strrep(imageFile,"nii","json"), 'r');
        bidsJson = jsondecode(fscanf(fid,"%s"));
        fclose(fid);

        if isfield(bidsJson,'acqpar') % hMRI toolbox style
            bidsJson = bidsJson.acqpar;
            weightedData(c).TE(:,fIdx) = bidsJson.EchoTime*1e-3;
            weightedData(c).TR(fIdx) = bidsJson.RepetitionTime*1e-3;
        else
            weightedData(c).TE(:,fIdx) = bidsJson.EchoTime;
            if isfield(bidsJson,'RepetitionTimeExcitation') % new BIDS
                weightedData(c).TR(fIdx) = bidsJson.RepetitionTimeExcitation;
            else % old BIDS
                weightedData(c).TR(fIdx) = bidsJson.RepetitionTime;
            end
            if isfield(bidsJson,'MTState')
                mtState(fIdx) = logical(bidsJson.MTState);
            end
        end
        fa(fIdx) = deg2rad(bidsJson.FlipAngle);

        assert(weightedData(c).TR(fIdx) == weightedData(c).TR(end), "TR must match within a contrast!")
        assert(fa(fIdx) == fa(end), "Flip angle must match within a contrast!")
        assert(mtState(fIdx) == mtState(end), "MTState must match within a contrast!")
    end
    weightedData(c).TE = weightedData(c).TE(:);
    assert(length(weightedData(c).TE) == nEchoes, "There must be as many TEs as files per contrast!")
    weightedData(c).TR = weightedData(c).TR(end);
    weightedData(c).fanom = fa(end);
    weightedData(c).MT = mtState(end);
    if length(weightedData(c).TE)>1
        doR2star = true;
    end
end

% The linear r2sfamethod cannot be used with MTw data
if strcmp(r2sfamethod,'linear') && any([weightedData.MT])
    error("r2sfamethod 'linear' cannot be used with MT-weighted contrast")
end

%% Fit R2*
if doR2star
    R2star = nan(Vref.dim);
    DeltaR2star = nan(Vref.dim);
    extrapolated = cell(length(V),1);
    for c = 1:length(V)
        extrapolated{c} = nan(Vref.dim);
    end
    spm_progress_bar('Init',Vref.dim(3),'R2* fit');
    for z=1:Vref.dim(3) % process data by slice
        for c = 1:length(V)
            nEchoes = length(V{c});
            weightedData(c).data = nan([Vref.dim(1:2),nEchoes]);
            for fIdx = 1:nEchoes
                weightedData(c).data(:,:,fIdx) = spm_slice_vol(V{c}(fIdx),spm_matrix([0 0 z]),Vref.dim(1:2),0);
            end
            weightedData(c).data(weightedData(c).data<eps) = eps;

            B1 = hmri_read_vols(spm_vol(char(b1map(c,:))),Vref,z,3)*b1scaling;
            weightedData(c).fa = weightedData(c).fanom*B1;
        end

        [R2star(:,:,z),extrapolatedz,DeltaR2star(:,:,z)] = weighted2R2s(weightedData,"WLS1",r2sfamethod);

        for c = 1:length(contrasts)
            extrapolated{c}(:,:,z) = extrapolatedz{c};
        end
        spm_progress_bar('Set',z);
    end
    spm_progress_bar('Clear');

    Vout = Vref;
    Vout.dt(1) = spm_type('float32');
    Vout.fname = char(fullfile(outdir,"R2starMap.nii"));
    spm_write_vol(Vout,R2star);

    Vout.fname = char(fullfile(outdir,"DeltaR2starMap.nii"));
    spm_write_vol(Vout,DeltaR2star);

    TEzerofile = cell(length(contrasts),1);
    for c = 1:length(contrasts)
        file = char(contrasts{c}(1));
        TEzerofile{c} = fullfile(char(outdir),spm_file(spm_file(file,'suffix',['_con-',num2str(c),'_TEzero']),'filename'));
        Vout.fname = TEzerofile{c};
        spm_write_vol(Vout,extrapolated{c});

        % also output a sidecar file
        json = jsondecode(fileread(strrep(file,".nii",".json")));
        json.EchoTime = 0;
        json.EchoNumber = 0;
        fid = fopen(strrep(TEzerofile{c},".nii",".json"), 'w');
        fprintf(fid, "%s", jsonencode(json, "PrettyPrint",true));
        fclose(fid);
    end

    clear R2star extrapolated
else
    TEzerofile = cell(length(contrasts),1);
    for c = 1:length(contrasts)
        TEzerofile{c} = char(contrasts{c});
    end
end

%%
% MT-weighted contrasts are excluded from the R1 and A fit: they are only used for MTsat
noMT = find(~[weightedData.MT]);
MTidx = find([weightedData.MT]);
for k = length(noMT):-1:1
    c = noMT(k);
    dat0(k).TR    = weightedData(c).TR;
    dat0(k).fanom = weightedData(c).fanom;
end

%% Fit R1 if we have enough contrasts
%TODO: Check that TEs of the data match.
if length(noMT)>1
    T1 = nan(Vref.dim);
    A  = nan(Vref.dim);
    mu = zeros(Vref.dim(1:2));
    MTsat = cell(1,length(MTidx));
    for m = 1:length(MTidx)
        MTsat{m} = nan(Vref.dim);
    end
    spm_progress_bar('Init',Vref.dim(3),'T1 fit');
    for z = 1:Vref.dim(3) % process data by slice
        for k = 1:length(noMT)
            c = noMT(k);
            dat0(k).data = hmri_read_vols(spm_vol(TEzerofile{c}),Vref,z,3);

            % voxelwise flip angle estimates
            B1 = hmri_read_vols(spm_vol(char(b1map(c,:))),Vref,z,3)*0.01;
            dat0(k).fa = B1*dat0(k).fanom;

            % compute mean signal for model comparison later
            mu = mu + dat0(k).data/length(noMT);
        end

        mask = dat0(1).data>threshold;

        [Aloc,T1loc]=weighted2AT1(dat0,1,mask);

        % compare residual from fit with residual assuming constant signal
        resfit = zeros(Vref.dim(1:2));
        resmu  = zeros(Vref.dim(1:2));
        for k=1:length(noMT)
            resfit = resfit + (dat0(k).data - Aloc.*hmri_test_utils.ernst(dat0(k).fa, dat0(k).TR, 1./T1loc)).^2;
            resmu  = resmu  + (dat0(k).data - mu).^2;
        end

        % Akaike information criterion as measure of goodness of fit
        aicfit = 2*2 + length(noMT)*log(resfit);
        aicmu  = 2*1 + length(noMT)*log(resmu);
        mubetter = aicmu < aicfit;

        % Replace A and T1 if constant signal gives better fit to data
        Aloc(mubetter)  = mu(mubetter);
        T1loc(mubetter) = nan;

        A(:,:,z)  = Aloc;
        T1(:,:,z) = T1loc;

        % MTsat from the MT-weighted contrasts (at TE=0), using the A and R1 just fitted
        for m = 1:length(MTidx)
            c = MTidx(m);
            MTw.data = hmri_read_vols(spm_vol(TEzerofile{c}),Vref,z,3);
            MTw.fa   = weightedData(c).fanom;
            MTw.TR   = weightedData(c).TR;
            MTw.B1   = hmri_read_vols(spm_vol(char(b1map(c,:))),Vref,z,3)*b1scaling;
            MTsat{m}(:,:,z) = hmri_calc_MTsat(MTw, Aloc, 1./T1loc);
        end

        spm_progress_bar('Set',z);
    end
    spm_progress_bar('Clear');

    Vout = Vref;
    Vout.dt(1) = spm_type('float32');

    VT1 = Vout;
    VT1.fname = char(fullfile(outdir,"T1map.nii"));
    spm_write_vol(VT1,T1);

    VR1 = Vout;
    VR1.fname = char(fullfile(outdir,"R1map.nii"));
    spm_write_vol(VR1,1./T1);

    VA = Vout;
    VA.fname = char(fullfile(outdir,"Amap.nii"));
    spm_write_vol(VA,A);

    for m = 1:length(MTidx)
        if length(MTidx)>1, tag = sprintf('_con-%d',MTidx(m)); else, tag = ''; end
        VMT = Vout;
        VMT.fname = char(fullfile(outdir,"MTsatmap"+tag+".nii"));
        spm_write_vol(VMT,MTsat{m});
    end

end
end
