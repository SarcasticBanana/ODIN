clear; clc; close all;

odinPath;

% read in ESA file and extract only data lines
raw = readlines("\studies\debrisDetection\MASTER_Data\altdecl_ODIN_2024_D010_050_t.txt");
fullRaw = raw(strlength(raw)~=0);
rawData = fullRaw(extract(fullRaw,1)~="#");

% extract altitudes, declinations, and densities
datalines = arrayfun(@(x) double(strsplit(x)),rawData,'UniformOutput',false);
dataMat = reshape([datalines{:}],[21 1440])';
alts = dataMat(:,2);
decs = deg2rad(dataMat(:,3)); % convert to radians!
dens = dataMat(:,end);

figure;
scatter3(alts,rad2deg(decs),dens,"filled","CData",dens);
ylim([-90 90]);
zscale('log');
grid on;
xlabel("Altitude Shell (km)");
ylabel("Declination (deg)");
zlabel("Spatial Density (1/km^3)");
title("Spatial Density at Declination and Altitude");

const.rE = 6378.137;

% calculate number of debris at each declination/altitude based on volume and density
rhos = const.rE+alts;
phis = pi/2-decs;
vols = 40*pi/3*sin(pi/72) * sin(phis).*(3*rhos.^2+25);
debrisCounts = vols.*dens;

figure;
scatter3(alts,rad2deg(decs),debrisCounts,"filled","CData",debrisCounts);
ylim([-90 90]);
grid on;
xlabel("Altitude Shell (km)");
ylabel("Declination (deg)");
zlabel("Number of Debris");
title("Debris Count at Declination and Altitude");
disp(['Counted ',num2str(round(sum(debrisCounts))),' total debris']);

altUniq = unique(alts);
decUniq = unique(decs);
nAlts = numel(altUniq);
nDecs = numel(decUniq);
debrisCounts2d = reshape(debrisCounts,[nDecs, nAlts]); % rows are declinations, cols are altitudes
debrisDens2d = reshape(dens,[nDecs, nAlts]); % rows are declinations, cols are altitudes

%% calculate inclination distribution
nIncs = 1000;
decUniqUpper = decUniq(decUniq>0);
incs = linspace(0,pi,nIncs)';
[decsmesh,altsmesh,incsmesh] = meshgrid(decUniqUpper,altUniq,incs);

Kmask = sin(incsmesh)>abs(sin(decsmesh));
K = zeros(nAlts,numel(decUniqUpper),nIncs);
K(Kmask) = 1./sqrt(max(1e-4,sin(incsmesh(Kmask)).^2-sin(decsmesh(Kmask)).^2));
dinc = median(diff(incs));

rhoModel = @(theta) densModel2D(theta,altUniq,incs,dinc,K);

% Suppose rhoTarget is [numel(altUniq) x numel(decUniqUpper)] on the same grid
rhoTarget = debrisDens2d(nDecs/2+1:end,:)';
validMask = ~isnan(rhoTarget) & isfinite(rhoTarget);
targetVec = rhoTarget(validMask);

% Initial guesses for 4 2D lobes: [A; mu_i; sig_i; mu_h; sig_h]
mu_i0  = deg2rad([65, 74, 83, 98]);
sig_i0 = ones(size(mu_i0)) * deg2rad(3);
mu_h0  = [800, 800, 830, 800];        % [km] anchored near the ~800 km peak
sig_h0 = ones(size(mu_i0)) * 50;      % [km]
A0     = ones(size(mu_i0)) * 1e-9;
c0_init = 1e-12;

theta0 = [c0_init; reshape([A0; mu_i0; sig_i0; mu_h0; sig_h0], [], 1)];

lb = [0;   reshape([zeros(size(mu_i0)); ...
                    zeros(size(mu_i0)); ...
                    ones(size(mu_i0))*deg2rad(0.1); ...
                    min(altUniq)*ones(size(mu_i0)); ...
                    10*ones(size(mu_i0))], [], 1)];

ub = [Inf; reshape([Inf(size(mu_i0)); ...
                    pi*ones(size(mu_i0)); ...
                    ones(size(mu_i0))*deg2rad(30); ...
                    max(altUniq)*ones(size(mu_i0)); ...
                    500*ones(size(mu_i0))], [], 1)];

resFun = @(th) localResiduals(th, altUniq, incs, dinc, K, validMask, targetVec);

opts = optimoptions('lsqnonlin', 'Display', 'iter');
thetaHat = lsqnonlin(resFun, theta0, lb, ub, opts);

rhoHat = rhoModel(thetaHat);

altsmesh2d = altsmesh(:,:,1);
decsmesh2d = decsmesh(:,:,1);
figure; hold on;
scatter3(altsmesh2d(:),decsmesh2d(:),rhoTarget(:),'b');
scatter3(altsmesh2d(:),decsmesh2d(:),rhoHat(:),'r');
view(3);

function r = localResiduals(theta, altVec, incVec, dInc, K, validMask, targetVec)
    rhoPred = densModel2D(theta, altVec, incVec, dInc, K);
    r = 1e9*(rhoPred(validMask) - targetVec);
end

function winc2D = inclinationWeight(theta, altVec, incs)
    c0 = theta(1);
    params = reshape(theta(2:end), 5, []);   % rows: [A; mu_i; sig_i; mu_h; sig_h]
    As     = params(1, :);
    mu_i   = params(2, :);
    sig_i  = params(3, :);
    mu_h   = params(4, :);
    sig_h  = params(5, :);

    % Separable 2D Gaussians: G_h is [nAlts x nLobes], G_i is [nIncs x nLobes]
    G_h = exp(-0.5 * ((altVec(:) - mu_h) ./ sig_h).^2);
    G_i = exp(-0.5 * ((incs(:)   - mu_i) ./ sig_i).^2);

    % Combine into [nAlts x nIncs], then broadcast across declination (dim 2)
    winc2D = c0 + G_h * (As .* G_i)';
end

function rho = densModel2D(theta, altVec, incs, dinc, K)
    winc2D = inclinationWeight(theta, altVec, incs);
    rho = sum(K .* reshape(winc2D, [numel(altVec), 1, numel(incs)]), 3) * dinc;
end

%% observed relative velocity and slant ranges from spacecraft position (over time) (hella optimized)
clearvars -except alts decs debrisDens2d thetaHat incs nIncs decUniq
doQualify = true;   % Toggle sensor qualification & transverse-speed math
cfg = config();
cfg.h = 600;
cfg.ode.dtOut = 60;
nOrbit = 14;
out = propagate(cfg, nOrbit);
N = length(out.t);

altsmesh = reshape(alts, [36, 40]);
decsmesh = reshape(decs, [36, 40]);

bRTN = [sind(66); 0; -cosd(66)];

alpha = deg2rad(1.49563646809545/2); % half width of sensor
xis = linspace(-1, 1, 10);
dxi = mean(diff(xis));
xis = xis(1:end-1) + dxi/2;
etas = linspace(-1, 1, 10);
deta = mean(diff(etas));
etas = etas(1:end-1) + deta/2;

rawSensorData = readtable("Sensor_Residence_Time_Trade 3.csv");
Rs = unique(rawSensorData.SlantRange_km);

if doQualify
    sizeFile = "\studies\debrisDetection\MASTER_Data\altsize_ODIN_2024_D010_070_t.txt";
    % qualify = buildDebrisQualification(sizeFile, rawSensorData);
    qualify = buildDebrisQualificationOptim(sizeFile, rawSensorData);
end

dR = (circshift(Rs, -1) - circshift(Rs, 1)) / 2;
dR(1) = dR(2);
dR(end) = dR(end-1);

xRTN = [0; 1; 0];
yRTN = cross(bRTN, xRTN);
QRTN = [xRTN yRTN bRTN];

% --- Precompute loop-invariant FOV geometry & differential volumes ---
nXi  = numel(xis);
nEta = numel(etas);
nR   = numel(Rs);
nFOV = nXi * nEta;

[xiGrid, etaGrid] = ndgrid(xis, etas);               % [nXi x nEta]
tanA = tan(alpha);
denom2D = sqrt(1 + (xiGrid.^2 + etaGrid.^2) * tanA^2);

% Unit ray vectors in camera frame and RTN frame: [3 x nXi x nEta]
usens = cat(3, xiGrid * tanA, etaGrid * tanA, ones(nXi, nEta)) ./ denom2D;
usens = permute(usens, [3, 1, 2]);
uRTN  = pagemtimes(QRTN, usens);
uRTN_mat = reshape(uRTN, [3, nFOV]);

% Differential volume dV: [nXi x nEta x nR]
Rgrid3 = reshape(Rs, [1, 1, nR]);
Rgrid4 = reshape(Rs, [1, 1, 1, nR]);
angFactor2D = (tanA^2) ./ (denom2D.^4);
dV = angFactor2D .* (Rgrid3.^2) .* reshape(dR, [1, 1, nR]) * dxi * deta;

% Spatial index maps for fast lookup after masking: [nXi x nEta x nR]
rIdx3   = repmat(reshape(1:nR,   [1, 1, nR]),   [nXi, nEta, 1]);
fovIdx3 = repmat(reshape(1:nFOV, [nXi, nEta]),  [1, 1, nR]);

% Interpolant built once outside the time loop (transposed to ndgrid format)
densInterp = griddedInterpolant(altsmesh', decsmesh', debrisDens2d', 'linear', 'none');

% Unpack fitted 2D inclination lobe parameters
c0     = thetaHat(1);
params = reshape(thetaHat(2:end), 5, []);
As     = params(1, :);
mu_i   = params(2, :);
sig_i  = params(3, :);
mu_h   = params(4, :);
sig_h  = params(5, :);

% Precompute inclination-side terms once outside the orbit loop
G_i    = exp(-0.5 * ((incs(:) - mu_i) ./ sig_i).^2); % [nIncs x nLobes]
incRow = incs(:)';                                   % [1 x nIncs]
sinInc = sin(incRow);                                % [1 x nIncs]
cosInc = cos(incRow);                                % [1 x nIncs]

% Define velocity [km/s] bin edges
vBins  = 0:0.25:16;
dv     = diff(vBins(:));             % [nVBins x 1]
nVBins = numel(vBins) - 1;

% Start a thread-based pool once (reuses an existing pool if already open)
pool = gcp('nocreate');
if isempty(pool)
    nWorkers = max(1, feature('numcores') - 2);   % Leave 2 cores free
    parpool("Threads", nWorkers);
end

% Extract loop-invariant scalars and cleanly sliceable arrays
Re      = cfg.Re;
mu      = cfg.mu;
dtStep  = cfg.ode.dtOut;
maxDec  = max(decUniq);
rSC_all = out.r;
vSC_all = out.v;
hSC_all = out.hvec;
binArea = dv .* dR(:)';

if ~doQualify
    qualify = []; % Ensure broadcast variable exists for parfor analyzer
end

% Preallocate all sliced outputs unconditionally
p_vR_all            = zeros(nVBins, nR, N);
p_v_all             = zeros(nVBins, N);
NinView             = zeros(N, 1);
meanRange_km        = nan(N, 1);
polarEdgeVolume_km3 = zeros(N, 1);

p_v_qual            = zeros(nVBins, N);
p_vR_qual           = zeros(nVBins, nR, N);
NqualHistory        = zeros(nVBins, nR, N);
NqualInView         = zeros(N, 1);
NqualOutsideBins    = zeros(N, 1);
Nsub3InView         = zeros(N, 1);
NqualSub3InView     = zeros(N, 1);
meanVperp_km_s      = nan(N, 1);
p_crossing          = zeros(N, 1);

% Optional thread-safe progress tracker (prints every completed steps)
dq = parallel.pool.DataQueue;
tStart = tic;
updateProgress(N, tStart, true);   % Reset persistent counter to 0 for this run
afterEach(dq, @(~) updateProgress(N, tStart, false));

% Single-precision broadcast constants for the heavy [nAct x nIncs] math
sinInc_s  = single(sinInc);
cosInc_s  = single(cosInc);
c0_s      = single(c0);
mu_h_s    = single(mu_h);
sig_h_s   = single(sig_h);
AsG_i_T_s = single((As .* G_i)');   % [nLobes x nIncs]
epsK_s    = single(1e-4);
zero_s    = single(0);

parfor it = 1:N
    rSC = rSC_all(:, it);
    vsc = vSC_all(:, it);

    RhatECI = rSC / norm(rSC);
    NECI    = hSC_all(:, it) / norm(hSC_all(:, it));
    TECI    = cross(NECI, RhatECI);
    QECI    = [RhatECI TECI NECI];

    % Rotate all FOV unit rays into ECI and scale by slant range: [3 x nXi x nEta x nR]
    uECI_mat = QECI * uRTN_mat;
    uECI     = reshape(uECI_mat, [3, nXi, nEta]);
    robsECI  = rSC + uECI .* Rgrid4;

    % Geocentric norm, altitude, and declination: [nXi x nEta x nR]
    robsNorm = reshape(vecnorm(robsECI, 2, 1), [nXi, nEta, nR]);
    hobsECI  = robsNorm - Re;
    sinDec   = max(-1, min(1, reshape(robsECI(3,:,:,:), [nXi, nEta, nR]) ./ robsNorm));
    decobs   = asin(sinDec);

    inAltitude = hobsECI >= 605 & hobsECI <= 995;
    polarEdgeVolume_km3(it) = sum(dV(inAltitude & abs(decobs) > maxDec));

    dens = densInterp(hobsECI, decobs);
    dens(isnan(dens) | ~inAltitude) = 0;
    w = dens .* dV;

    % Local per-step accumulators for clean parfor slicing
    pdf_it        = zeros(nVBins, nR);
    p_vR_all_it   = zeros(nVBins, nR);
    p_v_all_it    = zeros(nVBins, 1);
    p_v_qual_it   = zeros(nVBins, 1);
    p_vR_qual_it  = zeros(nVBins, nR);
    Nqual_vr_it   = zeros(nVBins, nR);

    active = w > 0;
    if any(active, 'all')
        nAct      = nnz(active);
        w_act     = w(active);                  % keep weights in double
        h_act     = hobsECI(active);
        dec_act   = decobs(active);
        rNorm_act = robsNorm(active);
        rIdx_act  = rIdx3(active);

        robs_mat = reshape(robsECI, [3, nFOV * nR]);
        robs_act = robs_mat(:, active);

        % Local orthonormal basis on active cells (cast to single for 3D expansion)
        alpha_act     = atan2(robs_act(2,:), robs_act(1,:));
        ehatr_act     = robs_act ./ reshape(rNorm_act, [1, nAct]);
        ehatphi_s     = single([-sin(alpha_act); cos(alpha_act); zeros(1, nAct)]);
        ehattheta_s   = single(cross(double(ehatphi_s), ehatr_act, 1));

        % Single-precision inputs for [nAct x nIncs] and [3 x nAct x nIncs] arrays
        h_act_s    = single(h_act);
        dec_act_s  = single(dec_act);
        vdeb_act_s = single(sqrt(mu ./ rNorm_act));
        vsc_s      = single(vsc);

        % Circular debris speed and horizontal components: [nAct x nIncs] (single)
        ratio  = cosInc_s ./ cos(dec_act_s);
        veast  = vdeb_act_s .* ratio;
        vnorth = vdeb_act_s .* sqrt(max(zero_s, 1 - ratio.^2));

        % Relative velocity in ECI (both branches): [3 x nAct x nIncs] (single)
        veast3       = reshape(veast,  [1, nAct, nIncs]);
        vnorth3      = reshape(vnorth, [1, nAct, nIncs]);
        vrelECI_asc  = (veast3 .* ehatphi_s + vnorth3 .* ehattheta_s) - vsc_s;
        vrelECI_desc = (veast3 .* ehatphi_s - vnorth3 .* ehattheta_s) - vsc_s;

        % Conditional inclination distribution p(i | h, dec): [nAct x nIncs] (single)
        G_h  = exp(-0.5 * ((h_act_s - mu_h_s) ./ sig_h_s).^2);
        winc = c0_s + G_h * AsG_i_T_s;

        diffSin2 = sinInc_s.^2 - sin(dec_act_s).^2;
        K_act    = zeros(nAct, nIncs, 'single');
        Kmask    = sinInc_s > abs(sin(dec_act_s));
        K_act(Kmask) = 1 ./ sqrt(max(epsK_s, diffSin2(Kmask)));

        q   = K_act .* winc;
        p_i = q ./ sum(q, 2);
        p_i(isnan(p_i)) = zero_s;

        % Scalar relative speeds: [nAct x nIncs] (single)
        vrelMag_asc  = reshape(vecnorm(vrelECI_asc,  2, 1), [nAct, nIncs]);
        vrelMag_desc = reshape(vecnorm(vrelECI_desc, 2, 1), [nAct, nIncs]);

        % Since w_act > 0 everywhere, w_branch > 0 is identical to p_i > 0
        nz = p_i > zero_s;
        if any(nz, 'all')
            [actRow, ~] = find(nz);

            % Cast back to double for binning, dot products, and qualify
            w_nz = 0.5 * w_act(actRow) .* double(p_i(nz));
            vAll = double([vrelMag_asc(nz); vrelMag_desc(nz)]);
            rAll = [rIdx_act(actRow); rIdx_act(actRow)];
            while any(rAll~=fix(rAll),'all')
                rAll = [rIdx_act(actRow); rIdx_act(actRow)];
            end
            wAll = [w_nz; w_nz];

            nInView_it       = sum(wAll);
            NinView(it)      = nInView_it;
            meanRange_km(it) = dot(wAll, Rs(rAll)) / nInView_it;

            vIdx    = discretize(vAll, vBins);
            ok      = ~isnan(vIdx);
            binSubs = [vIdx(ok), rAll(ok)];
            while any(binSubs~=fix(binSubs),'all')
              binSubs = [vIdx(ok), rAll(ok)];
            end

            N_vr = accumarray(binSubs, wAll(ok), [nVBins, nR], @sum, 0);

            pdf_it = N_vr ./ (sum(N_vr, 1) .* dv);
            pdf_it(isnan(pdf_it)) = 0;

            totalAll = sum(N_vr, 'all');
            if totalAll > 0
                p_vR_all_it = N_vr ./ (totalAll * binArea);
                p_v_all_it  = sum(N_vr, 2) ./ (totalAll * dv);
            end

            if doQualify
                % Camera-frame rotation velocity on active cells: [3 x nAct] (single)
                uECI_act     = uECI_mat(:, fovIdx3(active));
                R_act        = reshape(Rs(rIdx_act), [1, nAct]);
                omegaECI     = cross(rSC, vsc) / dot(rSC, rSC);
                vFrame_act_s = single(cross(repmat(omegaECI, [1, nAct]), uECI_act, 1) .* R_act);
                uECI_act_s   = single(uECI_act);

                % Apparent transverse speed [km/s]: [nAct x nIncs] (single)
                vAppAsc    = vrelECI_asc  - vFrame_act_s;
                vParAsc    = sum(uECI_act_s .* vAppAsc, 1);
                vPerp_asc  = reshape(sqrt(max(zero_s, sum(vAppAsc.^2, 1)  - vParAsc.^2)),  [nAct, nIncs]);

                vAppDesc   = vrelECI_desc - vFrame_act_s;
                vParDesc   = sum(uECI_act_s .* vAppDesc, 1);
                vPerp_desc = reshape(sqrt(max(zero_s, sum(vAppDesc.^2, 1) - vParDesc.^2)), [nAct, nIncs]);

                altAll         = [h_act(actRow); h_act(actRow)];
                speedForSensor = double([vPerp_asc(nz); vPerp_desc(nz)]);
                [pSizeQual, pQualSub3, pAllSub3] = qualify(altAll, rAll, speedForSensor);
                wQual = wAll .* pSizeQual;

                Nsub3InView(it)      = dot(wAll, pAllSub3);
                NqualSub3InView(it)  = dot(wAll, pQualSub3);
                NqualInView(it)      = sum(wQual);
                meanVperp_km_s(it)   = dot(wAll, speedForSensor) / nInView_it;
                NqualOutsideBins(it) = sum(wQual(~ok));

                Nqual_vr_it = accumarray(binSubs, wQual(ok), [nVBins, nR], @sum, 0);
                totalQual   = sum(Nqual_vr_it, 'all');
                if totalQual > 0
                    p_vR_qual_it = Nqual_vr_it ./ (totalQual * binArea);
                    p_v_qual_it  = sum(Nqual_vr_it, 2) ./ (totalQual * dv);
                end

                NqualRate      = sum(wQual .* speedForSensor ./ (2 * Rs(rAll) * tanA));
                p_crossing(it) = 1 - exp(-NqualRate * dtStep);
            end
        end
    end

    % Assign sliced outputs once per iteration
    p_vR_all(:,:,it)     = p_vR_all_it;
    p_v_all(:,it)        = p_v_all_it;
    p_v_qual(:,it)       = p_v_qual_it;
    p_vR_qual(:,:,it)    = p_vR_qual_it;
    NqualHistory(:,:,it) = Nqual_vr_it;

    send(dq, 1);
end

stopToc = toc(tStart);

fprintf("finished %i steps in %.2f seconds = %.2f minutes\n", N, stopToc, stopToc/60);

function updateProgress(N, tStart, doReset)
    persistent nDone
    if doReset || isempty(nDone)
        nDone = 0;
        return
    end
    nDone = nDone + 1;
    if mod(nDone, 1) == 0 || nDone == N
        elapsed = toc(tStart);
        eta = elapsed * (N / nDone - 1);
        fprintf("finished %04i/%i (%i%%, %.1fs left)\n", ...
            nDone, N, round(100 * nDone / N), eta);
    end
end

%% relative velocities encountered over orbit
decsc = atan2d(out.r(3,:),vecnorm(out.r(1:2,:)));
figure; hold on;
pvAllHist = histogram("BinEdges",vBins,"BinCounts",p_vgt_all(:,1));
pvQualHist = histogram("BinEdges",vBins,"BinCounts",p_vgt_qual(:,1));
legend("All Debris", "Qualified", "Location", "northwest");
xlabel("Relative Velocity (km/s)");
ylabel("pdf");
ylim([0 1.53]);
grid on; box on;
for it=2:N
    pause(0.1);
    drawnow;
    pvAllHist.BinCounts = p_vgt_all(:,it)';
    pvQualHist.BinCounts = p_vgt_qual(:,it)';
    title(sprintf("Time: %.0fs, Declination: %.2fdeg",out.t(it),decsc(it)));
end

%% Whole-orbit histogram and relative speed versus slant range animation
% Rerun this section for playback with the completed histories in memory.
framePause_s = 0.08;
nFrames = size(p_vgRt,3);
t = out.t(:);
if isdatetime(t) || isduration(t)
    t = seconds(t-t(1));
else
    t = double(t-t(1));
end
assert(numel(t)==nFrames && all(isfinite(t)) && all(diff(t)>0), ...
    'Expected one increasing timestamp per completed frame.');

% Sum qualified occupancy over range; average over elapsed orbit time.
bySpeed = reshape(sum(NqualHistory,2),numel(vBins)-1,nFrames);
if nFrames == 1
    meanBySpeed = bySpeed;
else
    meanBySpeed = trapz(t,bySpeed,2)/(t(end)-t(1));
end

% Replace only earlier copies of these two outputs when replaying.
delete(findall(groot,'Type','figure','Tag','debrisOrbitHistogram'));
delete(findall(groot,'Type','figure','Tag','debrisOrbitAnimation'));
fHist = figure('Name','Whole-orbit qualified occupancy','Color','w','Tag','debrisOrbitHistogram');
ax = axes(fHist);
hold on;
% histogram(ax,'BinEdges',vBins500,'BinCounts',meanBySpeed500.','FaceAlpha',0.25);
% histogram(ax,'BinEdges',vBins1k,'BinCounts',meanBySpeed1k.','FaceAlpha',0.25);
% legend("nIncs = 500","nIncs = 1000");
histogram(ax,'BinEdges',vBins,'BinCounts',meanBySpeed.','FaceColor',[0.10 0.42 0.65]);
xlabel(ax,'Total relative speed (km/s)');
ylabel(ax,'Mean qualified objects in view per bin');
title(ax,'Qualified debris over the whole orbit','Color','k');
grid(ax,'on'); ax.Color='w'; ax.XColor='k'; ax.YColor='k';

% fAnim = figure('Name','Relative speed versus slant range','Color','w','Tag','debrisOrbitAnimation');
% ax = axes(fAnim);
% rangeEdges = [Rs(1)-(Rs(2)-Rs(1))/2; (Rs(1:end-1)+Rs(2:end))/2; Rs(end)+(Rs(end)-Rs(end-1))/2];
% % pcolor requires one extra vertex on each axis to show every bin.
% h = pcolor(ax,vBins,rangeEdges,p_vrel([1:end end],[1:end end],1).');
% h.EdgeColor = 'none';
% ax.YDir='normal'; ax.Color='w'; ax.XColor='k'; ax.YColor='k';
% clim(ax,[0 max(eps,max(p_vrel,[],'all'))]);
% cb = colorbar(ax); cb.Color='k'; cb.Label.String='Conditional speed density (s/km)';
% xlabel(ax,'Total relative speed (km/s)'); ylabel(ax,'Slant range (km)');
% heading = title(ax,'','Color','k');
% view(3);
% for frame = 1:nFrames
%     if ~isgraphics(h), break; end
%     h.ZData = p_vrel([1:end end],[1:end end],frame).';
%     h.CData = p_vrel([1:end end],[1:end end],frame).';
%     zlim([0 2]);
%     heading.String = sprintf('Relative speed at each range | Orbit sample %d of %d',frame,nFrames);
%     drawnow;
%     pause(framePause_s);
% end

%% Qualified objects in the FOV versus spacecraft argument of latitude
% Optional: replace [] with a logical vector aligned with out.t.
% Example: contactMask = groundStationInView(:);
contactMask = [];

% Recover the total from the speed-range bins at each orbit sample.
% NqualOutsideBins includes qualified objects outside the plotted speed range.
time = out.t(:);
nSamples = numel(time);
qualifiedFromBins = reshape(sum(NqualHistory, [1 2]), [], 1) ...
    + NqualOutsideBins(:);
qualifiedInFOV = NqualInView(:);

% The two independently accumulated totals should agree to roundoff.
maxDifference = max(abs(qualifiedFromBins - qualifiedInFOV));
fprintf('Maximum difference between direct and binned totals: %.3g objects\n', ...
    maxDifference);

% Argument of latitude u is measured in the direction of motion from the
% ascending node. It remains well defined for this inclined circular orbit.
% Each column of out.r and out.hvec corresponds to one time sample.
rHat = out.r ./ vecnorm(out.r, 2, 1);
hHat = out.hvec ./ vecnorm(out.hvec, 2, 1);

% Ascending-node direction = ECI north pole crossed with orbit normal.
nodeECI = [-hHat(2,:); hHat(1,:); zeros(1,nSamples)];
nodeHat = nodeECI ./ vecnorm(nodeECI, 2, 1);
quarterOrbitHat = cross(hHat, nodeHat, 1);

uDeg = mod(atan2d(sum(rHat .* quarterOrbitHat, 1), ...
    sum(rHat .* nodeHat, 1)), 360).';

% Keep the table in time order for comparison with communications windows.
orbitOpportunity = table((1:nSamples).', time, uDeg, qualifiedInFOV, ...
    'VariableNames', {'Sample','Time','ArgumentOfLatitude_deg','QualifiedInFOV'});

if ~isempty(contactMask)
    assert(islogical(contactMask) && numel(contactMask) == nSamples, ...
        'contactMask must contain one logical value per orbit sample.');
    orbitOpportunity.InContact = contactMask(:);
end

% Sort only the plotted coordinates so the line does not jump from 360 to 0.
% The current driver propagates one orbit (nOrbit = 1).
[uPlot, order] = sort(uDeg);
[peakQualified, peakIdx] = max(qualifiedInFOV);

figure('Name','Qualified objects versus orbit position','Color','w');
ax = axes;
plot(ax, uPlot, qualifiedInFOV(order), '-', 'LineWidth', 1.6, ...
    'Color', [0.10 0.36 0.65], 'DisplayName', 'Qualified objects in FOV');
hold(ax,'on');

if ~isempty(contactMask) && any(contactMask)
    plot(ax, uDeg(contactMask), qualifiedInFOV(contactMask), 'o', ...
        'Color', [0.85 0.35 0.08], 'MarkerSize', 5, ...
        'DisplayName', 'During communications contact');
end

plot(ax, uDeg(peakIdx), peakQualified, 'kp', ...
    'MarkerFaceColor', 'y', 'MarkerSize', 11, 'DisplayName', 'Sampled peak');
xlim(ax,[0 360]);
xticks(ax,0:45:360);
grid(ax,'on');
ax.Color = 'w';
ax.XColor = 'k';
ax.YColor = 'k';
xlabel(ax,'Spacecraft argument of latitude, u (deg)');
ylabel(ax,'Expected qualified objects in FOV');
title(ax,'Qualified debris in view versus orbit position','Color','k');
legend(ax,'Location','best');

fprintf('\nPeak sampled occupancy: %.6g qualified objects at u = %.2f deg\n', ...
    peakQualified, uDeg(peakIdx));
%disp(orbitOpportunity(peakIdx,:));

%% Science-size debris over one reference orbit: 1 <= D < 3 cm

[uPlotSub3, idxSub3] = sort(uDeg(:));
allSub3  = Nsub3InView(idxSub3);
qualSub3 = NqualSub3InView(idxSub3);

pctSub3 = nan(size(allSub3));
populated = allSub3 > 0;
pctSub3(populated) = 100 * qualSub3(populated) ./ allSub3(populated);

% The qualified science population must be a subset of both parent groups.
tol = 1e-12 * max(1, max(NinView(:)));
assert(all(NqualSub3InView <= Nsub3InView + tol) && ...
    all(NqualSub3InView <= NqualInView(:) + tol) && ...
    all(Nsub3InView <= NinView(:) + tol), ...
    'Sub-3 cm occupancy exceeds its parent population.');

figure('Color','w','Name','Science-size debris over the reference orbit');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

ax1 = nexttile;
plot(uPlotSub3, allSub3, '--', 'LineWidth',1.5);
hold on
plot(uPlotSub3, qualSub3, '-', 'LineWidth',1.8);
ylabel('Expected objects in FOV');
title('Science-size debris in view, 1 \leq D < 3 cm');
legend('All science-size debris','Sensor-qualified science-size debris', ...
    'Location','best');
grid on

ax2 = nexttile;
plot(uPlotSub3, pctSub3, 'LineWidth',1.8);
ylabel('Qualified fraction (%)');
xlabel('Spacecraft argument of latitude (deg)');
title('Fraction of the science-size population that qualifies');
grid on

linkaxes([ax1 ax2],'x');
xlim([0 360]);
xticks(ax1,0:45:360);
xticks(ax2,0:45:360);
set([ax1 ax2],'Color','w','XColor','k','YColor','k');

%% Diagnose the high-latitude dips
% Fraction of modeled in-view debris that passes Hunter's sensor threshold.
qualFraction = NqualInView(:) ./ NinView(:);
qualFraction(NinView(:) == 0) = NaN;

figure('Color','w','Name','Polar occupancy diagnostic');
tiledlayout(2,1,'TileSpacing','compact');

ax1 = nexttile;
plot(uDeg(order), NinView(order), '--', ...
    uDeg(order), NqualInView(order), '-', 'LineWidth',1.5);
ylabel('Expected objects in FOV');
legend('All modeled 1–5 cm debris','Sensor-qualified debris','Location','best');
title('Does the dip appear before sensor qualification?');

ax2 = nexttile;
plot(uDeg(order), 100*qualFraction(order), 'LineWidth',1.5);
ylabel('Qualified fraction (%)');
xlabel('Spacecraft argument of latitude (deg)');

for ax = [ax1 ax2]
    xline(ax,90,':','HandleVisibility','off');
    xline(ax,270,':','HandleVisibility','off');
    xlim(ax,[0 360]); xticks(ax,0:45:360); grid(ax,'on');
    ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
end

%% Compare population-weighted range and apparent speed by orbit position
% Requires uDeg from the argument-of-latitude section.
[uPlot, order] = sort(uDeg(:));
qualifiedPct = 100 * NqualInView(:) ./ NinView(:);
qualifiedPct(NinView(:) == 0) = NaN;

% Report actual sampled angles because the orbit grid may miss the targets.
targetDeg = [90; 100; 260; 270];
angleError = abs(mod(uDeg(:) - targetDeg.' + 180, 360) - 180);
[~, idx] = min(angleError, [], 1);
idx = idx(:);

polarComparison = table(targetDeg, uDeg(idx), meanRange_km(idx), ...
    meanVperp_km_s(idx), qualifiedPct(idx), ...
    'VariableNames', {'TargetU_deg','SampledU_deg','MeanRange_km', ...
    'MeanVperp_km_s','Qualified_pct'});
%disp(polarComparison);

figure('Color','w','Name','Range, transverse speed, and qualification');
layout = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
series = [meanRange_km, meanVperp_km_s, qualifiedPct];
labels = {'Mean slant range (km)', 'Mean transverse speed (km/s)', ...
    'Qualified fraction (%)'};

for j = 1:3
    ax = nexttile(layout);
    plot(ax, uPlot, series(order,j), 'LineWidth',1.5);
    hold(ax,'on');
    plot(ax, uDeg(idx), series(idx,j), 'ko', 'MarkerFaceColor','w');
    xline(ax,90,':');
    xline(ax,270,':');
    xlim(ax,[0 360]);
    xticks(ax,0:45:360);
    ylabel(ax,labels{j});
    grid(ax,'on');
    ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
end
xlabel(ax,'Spacecraft argument of latitude (deg)');
title(layout,'Debris in the FOV before sensor qualification','Color','k');


%% Downlink windows and missed qualified observing exposure

% Optional: supply a qualified passage rate [detections/s], aligned with out.t.
% Leave empty when only NinView and NqualInView are available.
qualifiedRate_per_s = [];

% Default station set from stations.m. Overlapping contacts are already merged.
[dl, stationContacts] = downlinkTimes(out, cfg);
dl = dl(dl(:,2) > dl(:,1), :);       % Keep positive-duration intervals
tSec = out.t(:);                     % Same seconds and time origin as dl
nQual = NqualInView(:);
assert(numel(tSec) == numel(nQual) && numel(tSec) >= 2 && all(diff(tSec) > 0), ...
    'Expected one qualified occupancy value per increasing orbit timestamp.');

% Unwrap in TIME order so interpolation across 359 -> 0 deg follows the orbit.
% The axis tick labels below are converted back to conventional 0–360 deg.
uContinuous = rad2deg(unwrap(deg2rad(uDeg(:))));

hasRate = ~isempty(qualifiedRate_per_s);
if hasRate
    qualifiedRate_per_s = qualifiedRate_per_s(:);
    assert(numel(qualifiedRate_per_s) == numel(tSec) && ...
        all(isfinite(qualifiedRate_per_s) & qualifiedRate_per_s >= 0), ...
        'Supply one finite, nonnegative passage rate per orbit timestamp.');
end

% Integrate to the actual contact boundaries, including short contacts
% that begin and end between two propagation samples.
nWindows = size(dl,1);
duration_s = dl(:,2) - dl(:,1);
lostExposure = zeros(nWindows,1);     % qualified object-seconds
lostDetections = zeros(nWindows,1);   % used only when a passage rate is supplied

for k = 1:nWindows
    aos = dl(k,1);
    los = dl(k,2);
    inside = tSec > aos & tSec < los;
    tw = [aos; tSec(inside); los];

    lostExposure(k) = trapz(tw, interp1(tSec, nQual, tw, 'linear'));
    if hasRate
        lostDetections(k) = trapz(tw, ...
            interp1(tSec, qualifiedRate_per_s, tw, 'linear'));
    end
end

% Report where each contact occurs and what it costs.
uStart = interp1(tSec, uContinuous, dl(:,1), 'linear');
uEnd   = interp1(tSec, uContinuous, dl(:,2), 'linear');
downlinkReport = table(dl(:,1), dl(:,2), duration_s, ...
    mod(uStart,360), mod(uEnd,360), lostExposure, ...
    'VariableNames', {'Start_s','End_s','Duration_s','StartU_deg', ...
    'EndU_deg','MissedQualifiedObjectSeconds'});
if hasRate
    downlinkReport.ExpectedMissedDetections = lostDetections;
end
disp(downlinkReport);

orbitExposure = trapz(tSec, nQual);
fprintf('\nDownlink time: %.2f min (%.2f%% of modeled time)\n', ...
    sum(duration_s)/60, 100*sum(duration_s)/(tSec(end)-tSec(1)));
fprintf('Qualified exposure missed: %.5g of %.5g object-s\n', ...
    sum(lostExposure), orbitExposure);
if orbitExposure > 0
    fprintf('Qualified exposure lost: %.2f%%\n', ...
        100*sum(lostExposure)/orbitExposure);
end
if hasRate
    fprintf('Expected missed detections: %.4g\n', sum(lostDetections));
end

%% Ten-day exposure using one reference orbit of debris occupancy
% Reference inputs from the one-orbit debris calculation:
%   out, cfg, uDeg, NqualInView, NqualSub3InView
%
% The two occupancy columns below are [all qualified, sub-3 cm qualified].
% Both are expected objects in the FOV. Integration gives object-seconds.

missionDuration_s = 10 * 86400;

%% 1. Build a periodic occupancy profile from the reference orbit
refAngle = mod(uDeg(:), 360);
refOccupancy = [NqualInView(:), NqualSub3InView(:)];

assert(numel(refAngle) == size(refOccupancy,1), ...
    'Expected one reference angle for each occupancy sample.');
assert(all(isfinite(refAngle)) && all(isfinite(refOccupancy),'all'), ...
    'Reference angles and occupancy must be finite.');

% Sort by angle. Average any exact duplicate phases, such as 0 and 360 deg.
[phaseDeg, ~, phaseGroup] = unique(refAngle);
profile = [accumarray(phaseGroup, refOccupancy(:,1), [], @mean), ...
           accumarray(phaseGroup, refOccupancy(:,2), [], @mean)];

% Confirm the reference samples cover a full revolution without a large gap.
phaseGaps = diff([phaseDeg; phaseDeg(1) + 360]);
assert(numel(phaseDeg) >= 3 && max(phaseGaps) < 3*median(phaseGaps), ...
    'Check that uDeg contains one fully sampled reference orbit.');

% Extend across the ascending node for continuous interpolation at 0/360 deg.
phasePeriodic = [phaseDeg(end)-360; phaseDeg; phaseDeg(1)+360];
profilePeriodic = [profile(end,:); profile; profile(1,:)];

%% 2. Propagate enough whole orbits to cover exactly ten days
referenceSpan_s = out.t(end) - out.t(1);
assert(referenceSpan_s > 0, 'Reference orbit duration must be positive.');

nMissionOrbits = ceil(missionDuration_s / referenceSpan_s);
missionOut = propagate(cfg, nMissionOrbits);

% A propagator can omit the final endpoint from its output grid.
if missionOut.t(end) - missionOut.t(1) < missionDuration_s
    nMissionOrbits = nMissionOrbits + 1;
    missionOut = propagate(cfg, nMissionOrbits);
end

tProp = missionOut.t(:);
tStart = tProp(1);
tStop = tStart + missionDuration_s;
assert(all(diff(tProp) > 0) && tProp(end) >= tStop, ...
    'Propagated timestamps must increase and cover the ten-day interval.');

%% 3. Recover mission argument of latitude from the propagated states
% Same ascending-node convention as the existing reference-orbit plot.
rHatMission = missionOut.r ./ vecnorm(missionOut.r, 2, 1);
hHatMission = missionOut.hvec ./ vecnorm(missionOut.hvec, 2, 1);

nodeMission = [-hHatMission(2,:); hHatMission(1,:); zeros(1,numel(tProp))];
nodeMission = nodeMission ./ vecnorm(nodeMission, 2, 1);
quarterMission = cross(hHatMission, nodeMission, 1);

phaseProp = atan2(sum(rHatMission .* quarterMission, 1), ...
                  sum(rHatMission .* nodeMission, 1)).';
phaseProp = rad2deg(unwrap(phaseProp));

%% 4. Get actual ten-day contact and pointing windows
% downlinkTimes already adds the pointing buffers and merges overlaps.
missionDL = downlinkTimes(missionOut, cfg);
missionDL(:,1) = max(missionDL(:,1), tStart);
missionDL(:,2) = min(missionDL(:,2), tStop);
missionDL = missionDL(missionDL(:,2) > missionDL(:,1), :);

%% 5. Evaluate occupancy and integrate exposure
% Include every reference-profile breakpoint crossed during the mission.
% This preserves narrow peaks and dips even when the mission timestamps
% fall at different phases than the reference-orbit timestamps.
assert(all(diff(phaseProp) > 0), ...
    'Expected increasing unwrapped argument of latitude.');

firstRev = floor(phaseProp(1)/360) - 1;
lastRev  = ceil(phaseProp(end)/360) + 1;
phaseBreaks = reshape(phaseDeg + 360*(firstRev:lastRev), [], 1);
phaseBreaks = phaseBreaks(phaseBreaks > phaseProp(1) & ...
                          phaseBreaks < phaseProp(end));
tBreaks = interp1(phaseProp, tProp, phaseBreaks, 'linear');

% Include the exact day-10 endpoint and each buffered downtime boundary.
tMission = unique([tStart; tStop; ...
                   tProp(tProp > tStart & tProp < tStop); ...
                   tBreaks(tBreaks > tStart & tBreaks < tStop); ...
                   missionDL(:)]);

uMission = mod(interp1(tProp, phaseProp, tMission, 'linear'), 360);
nMission = interp1(phasePeriodic, profilePeriodic, uMission, 'linear');

% Cumulative integral permits a lookup at each downtime boundary.
cumExposure = cumtrapz(tMission, nMission, 1);
totalExposure = cumExposure(end,:);
lostExposure = zeros(1,2);

if ~isempty(missionDL)
    atStart = interp1(tMission, cumExposure, missionDL(:,1), 'linear');
    atEnd   = interp1(tMission, cumExposure, missionDL(:,2), 'linear');
    lostExposure = sum(atEnd - atStart, 1);
end

availableExposure = totalExposure - lostExposure;
lostPct = nan(1,2);
positive = totalExposure > 0;
lostPct(positive) = 100 * lostExposure(positive) ./ totalExposure(positive);

missionExposureReport = table( ...
    ["1 <= D < 5 cm"; "1 <= D < 3 cm"], ...
    totalExposure(:), lostExposure(:), availableExposure(:), lostPct(:), ...
    'VariableNames', {'DiameterBand','Total_object_s','Lost_object_s', ...
                      'Available_object_s','ExposureLost_pct'});

downtime_s = sum(missionDL(:,2) - missionDL(:,1));
fprintf('\nTen-day analysis using %d propagated whole orbits.\n', nMissionOrbits);
fprintf('Buffered downtime: %.1f min (%.2f%% of mission time).\n', ...
    downtime_s/60, 100*downtime_s/missionDuration_s);
disp(missionExposureReport);

%% Figure 7: qualified debris during an actual TrollSat contact
% Reuses missionOut, missionDL, tMission, nMission, tProp, and phaseProp
% from the ten-day analysis. No debris calculations are repeated.

st = stations();
disp(struct2table(st(:)));  % Confirm enabled order: Svalbard, TrollSat.
trollIdx = 2;

% Use raw station access to select an orbit with an actual radio contact.
% downlinkTimes returns the corresponding payload-off windows separately.
[trollDL, trollContacts] = downlinkTimes(missionOut, cfg, st(trollIdx));
rawContact = trollContacts{1};
aos = rawContact.aos(:);
los = rawContact.los(:);
aos(isnan(aos)) = tProp(1);
los(isnan(los)) = tProp(end);

% Choose the first contact whose midpoint falls in a complete mission orbit.
% Count revolutions from the initial propagated phase.
contactMid = (aos + los)/2;
midPhase = interp1(tProp, phaseProp, contactMid, 'linear');
orbitIndex = floor((midPhase - phaseProp(1))/360);  % zero-based
orbitStartPhase = phaseProp(1) + 360*orbitIndex;
endMissionPhase = interp1(tProp, phaseProp, tMission(end), 'linear');

pick = find(los > aos & contactMid >= tMission(1) & ...
    orbitStartPhase + 360 <= endMissionPhase, 1, 'first');

if isempty(pick)
    fprintf(['Figure 7: no TrollSat contact found on a complete orbit ' ...
        'within the ten-day interval.\n']);
else
    phase0 = orbitStartPhase(pick);
    orbitTimes = interp1(phaseProp, tProp, [phase0, phase0+360], 'linear');
    ta = orbitTimes(1);
    tb = orbitTimes(2);

    % Include exact orbit boundaries and reuse the full-population profile.
    tt = [ta; tMission(tMission > ta & tMission < tb); tb];
    uu = interp1(tProp, phaseProp, tt, 'linear') - phase0 + mod(phase0,360);
    yy = interp1(tMission, nMission(:,1), tt, 'linear');
    yTop = 1.08*max(yy);
    if yTop <= 0, yTop = 1; end

    fig = figure(7);
    clf(fig);
    set(fig,'Color','w','Name','Qualified debris and TrollSat contact');
    ax = axes('Parent',fig);
    hold(ax,'on');

    % Draw each station's downtime in orange and label it by station name.
    % st(1) = KSAT Svalbard and st(trollIdx) = KSAT TrollSat.
    svalbardDL = downlinkTimes(missionOut, cfg, st(1));
    windowSets = {svalbardDL, trollDL};
    stationNames = {'KSAT Svalbard', 'KSAT TrollSat'};
    orange = [0.95 0.66 0.28];

    for j = 1:numel(windowSets)
        windows = windowSets{j};
        for k = 1:size(windows,1)
            left  = max(ta, windows(k,1));
            right = min(tb, windows(k,2));
            if right <= left, continue; end

            span = interp1(tProp, phaseProp, [left right], 'linear') ...
                - phase0 + mod(phase0,360);

            patch(ax, span([1 2 2 1]), [0 0 yTop yTop], orange, ...
                'FaceAlpha',0.30, 'EdgeColor','none', ...
                'HandleVisibility','off');

            text(ax, mean(span), 0.95*yTop, stationNames{j}, ...
                'HorizontalAlignment','center', 'VerticalAlignment','top', ...
                'Color','k', 'FontWeight','bold', 'HandleVisibility','off');
        end
    end

    plot(ax,uu,yy,'LineWidth',1.7,'Color',[0.10 0.35 0.65], ...
        'DisplayName','Qualified objects in FOV');
    xlim(ax,[uu(1) uu(end)]);
    ylim(ax,[0 yTop]);
    ticks = (45*ceil(uu(1)/45)):45:(45*floor(uu(end)/45));
    xticks(ax,ticks);
    xticklabels(ax,string(mod(ticks,360)));
    xlabel(ax,'Spacecraft argument of latitude (deg)');
    ylabel(ax,'Expected qualified objects in FOV');
    title(ax,sprintf('Qualified debris during TrollSat contact | Orbit %d', ...
        orbitIndex(pick)+1));
    grid(ax,'on');
    legend(ax,'Location','best');

    fprintf('Selected TrollSat contact: orbit %d, peak elevation %.1f deg.\n', ...
        orbitIndex(pick)+1, rawContact.elMax(pick));
end

%% Daily and five-year qualified exposure by diameter
% Existing report: row 1 = 1 <= D < 5 cm, row 2 = 1 <= D < 3 cm.
available10d = missionExposureReport.Available_object_s;

diameterBand = ["1 <= D < 3 cm"; "3 <= D < 5 cm"];
exposure10d = [available10d(2); available10d(1) - available10d(2)];

modeledDays = (tMission(end) - tMission(1)) / 86400;
missionDays = 5 * 365.25;

meanDailyExposure = exposure10d / modeledDays;
fiveYearExposure  = meanDailyExposure * missionDays;

diameterExposureReport = table(diameterBand, exposure10d, ...
    meanDailyExposure, fiveYearExposure, ...
    'VariableNames', {'DiameterBand','Available10d_object_s', ...
    'MeanDaily_object_s','FiveYear_object_s'});
disp(diameterExposureReport);


%% Expected Detections
debrisPassageCounts;