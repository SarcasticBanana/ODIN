clear; close all; clc;

odinPath;

%% orbit
cfg = config();
cfg.h = 600;                  % Your chosen altitude [km]
cfg.ode.dtOut = 60;
% nOrbit = 14;
nOrbit = 150; % 10 days
% nOrbit = 10;
out = propagate(cfg, nOrbit);     % Ale's orbit calculation
N = length(out.t);
% decs = atan2d(out.r(3,:),vecnorm(out.r(1:2,:)));
% figure; plot(out.t,decs);
% figure; plot(decs(islocalmax(decs)))

%% data rates
nx = 2560;
ny = 2560;
% uncomment to generate new noise data (longer is better but will take more time)
% noiseSteadyState = load('model/Payload Models/Event Data Simulation Model/censusNoise/steadyState.mat');
% tSim = 10;
% [events,~] = eventDataStreamFun(nx, ny, -nx, -ny, 0, 0, 0, tSim, noiseSteadyState.steadyStateUps, false);
% save("studies/CDHpipeline/noiseEvents.mat","events");
load("noiseEvents.mat");
nEvents = length(events);
events = events(round(nEvents/10):end,:);
events(:,4) = events(:,4)-events(1,4);

times = events(:,4);
tBin = 0.01;
tCenters = tBin/2:tBin:times(end)-tBin/2;
binStarts = 0:tBin:times(end)-tBin;
bps = zeros(numel(binStarts),1);
for i=1:numel(binStarts)
    xTimes = times(times>binStarts(i) & times<binStarts(i)+tBin);
    yNs = 1:numel(xTimes);
    [p,~] = polyfit(xTimes,yNs,1);
    bps(i) = p(1)*(2560^2)/(nx*ny)*64;
end

dataRate.mean = mean(bps);
dataRate.std = std(bps);

dataRates = linspace(min(bps),max(bps));
gaussianPDF = exp(-(dataRates-dataRate.mean).^2/(2*dataRate.std^2))/sqrt(2*pi*dataRate.std^2);
figure; hold on;
histogram(bps/1e6,"Normalization","pdf");
plot(dataRates/1e6,gaussianPDF*1e6);
box on;
legend("Data Rate Samples","Fit Gaussian");
xlabel("Data Rate (Mbps)");
ylabel("PDF");
exportgraphics(gcf,"studies/CDHpipeline/figures/dataRateHist.pdf","ContentType","vector");

%% debris probabilities
load("studies\debrisDetection\debrisRateSaves\14orbits.mat");
p_crossing = debrisRates.p_crossing;
p_v_qual = debrisRates.p_v_qual;
p_vR_qual = debrisRates.p_vR_qual;
vBins = debrisRates.vBins;
dv = debrisRates.dv;
vCenters = vBins(1:end-1)+dv/2;

Rs = debrisRates.Rs;
dR = debrisRates.dR;
binArea  = dv .* dR(:)';

extendFactor = floor(length(out.t)/length(p_crossing));
remainingExtend = length(out.t)-length(p_crossing)*extendFactor;
p_crossExtend = [repmat(p_crossing,[extendFactor,1]); p_crossing(1:remainingExtend)];
p_vQualExtend = [repmat(p_v_qual,[1,extendFactor]), p_v_qual(:,1:remainingExtend)];
p_vRExtend = cat(3,repmat(p_vR_qual,[1,1,extendFactor]), p_vR_qual(:,:,1:remainingExtend));

%%
figure("Position",[0.5 0.5 16 4]);
plot(out.t/out.T,p_crossExtend);
xlabel("# Orbit");
ylabel("Probability");
grid on; box on;
exportgraphics(gcf,"studies/CDHpipeline/figures/debrisCrossingProbability.pdf","ContentType","vector");

pMaxIdx = p_crossExtend==max(p_crossExtend);
decsc = atan2d(out.r(3,:),vecnorm(out.r(1:2,:)));
figure; hold on;
pvQualHist = histogram("BinEdges",vBins,"BinCounts",p_vQualExtend(:,pMaxIdx));
grid on; box on;
xlabel("Relative Velocity (km/s)");
ylabel("Probability");
title(sprintf("Time: %.0fs, Declination: %.2fdeg",out.t(pMaxIdx),decsc(pMaxIdx)));
exportgraphics(gcf,"studies/CDHpipeline/figures/relativeVelocityDistribution.pdf","ContentType","vector");

%% downlink intervals
st = stations();
[dl,c] = downlinkTimes(out,cfg,st);
DLIntervals = dl';

%% other
K_DL = 56e6; % 56 Mbps, probably
R_GNC = 230.4e3; % XACT baud: 230.4kHz
R_EPS = 100; % 100 b/s
R_Struct = 100;
headerBits = 48;
dataBitsPerHeader = 65536*8;
packetizationInflation = (headerBits+dataBitsPerHeader)/dataBitsPerHeader;
pi_cAvg = 2.2357;
pi_c = @() (randn*0.0282+pi_cAvg)/packetizationInflation; % compression ratio,
storage_cap = 0.8*256e9*8; % [b] Upper bound on storage SD card (80% of 256GB)

% dt = 10;
dt = 60;

phase_type = "Calibration";
% phase_type = "Autodetection";

t_vec = (0:dt:out.t(end))';
nSteps = numel(t_vec);
D = zeros(nSteps, 1);
dDdt = zeros(nSteps,1);
D_DLtot = zeros(nSteps,1);

totalToc = 0;
nextPrint = 0.1;
for k = 1:nSteps
    tic;

    pi_cVal = pi_c();
    if phase_type == "Calibration"
        downlinking = any(arrayfun(@(i) t_vec(k)>=DLIntervals(1,i) & t_vec(k)<=DLIntervals(2,i),1:width(DLIntervals)));
        R_payload = randn*dataRate.std+dataRate.mean * double(~downlinking);
        DEvent = dt*R_payload/pi_cVal;
    elseif phase_type == "Autodetection"
        downlinking = D(k)>storage_cap && any(arrayfun(@(i) t_vec(k)>=DLIntervals(1,i) & t_vec(k)<=DLIntervals(2,i),1:width(DLIntervals)));

        if rand<=interp1(out.t,p_crossExtend,t_vec(k)) && ~downlinking
            pdf2D    = p_vRExtend(:,:,k);                   % or p_vR_all(:,:,it)
            probs    = reshape(pdf2D .* binArea, [], 1);    % discrete probability per (v, R) bin
            
            activeIdx   = find(probs > eps(sum(probs)));
            activeProbs = probs(activeIdx);
            activeProbs = activeProbs / sum(activeProbs);
        
            cdfEdges = [0; cumsum(activeProbs)];
            cdfEdges(end) = 1;
        
            localIdx     = discretize(rand, cdfEdges);
            linIdx       = activeIdx(localIdx);
            [vBin, rBin] = ind2sub([length(dv), length(dR)], linIdx);
        
            % Draw continuously inside each selected (v, R) bin
            vEdges   = vBins(:);
            vEvent = vEdges(vBin) + rand .* dv(vBin);
            REvent = Rs(rBin)     + (rand - 0.5) .* dR(rBin);

            % Vpix = V (km/s) * (focalLength / slantRange) / pixelPitch =approx= 15e3*(0.475/200e3)/4.86e-6
            % REvent = 200e3; % need to random sample this
            Vpixel = vEvent*1e3*0.475/(REvent*1e3)/4.86e-6;

            theta = (pi/2)*rand; % random debris direction
            y0 = randi([0, ny]);
            TEvent = min(nx ./ (Vpixel .* cos(theta)), (ny - y0) ./ (Vpixel .* sin(theta)));
            DEvent = min(TEvent,dt)*(randn*dataRate.std+dataRate.mean);
            % DEvent = TEvent*(randn*dataRate.std+dataRate.mean);
            % fprintf("Event produced %.0f Mb of data (%.2f km/s crosses in %.2f sec)\n",DEvent/1e6,vEvent,TEvent);
            % if TEvent>60
            %     keyboard;
            % end
        else
            DEvent = 0;
        end
    end

    % only downlink data that you can downlink
    K_DLmin = min(D(k) + 1/pi_cVal*(R_GNC+R_EPS+R_Struct),K_DL) * double(downlinking);

    % disp(num2str(t));

    % if t>5797
    %     keyboard;
    % end
    dDdt(k) = 1/pi_cVal*(R_GNC+R_EPS+R_Struct) - K_DLmin;

    if k < nSteps
        D(k+1) = max(D(k) + dt*dDdt(k) + DEvent, 0);   % stored data can't go negative
        D_DLtot(k+1) = D_DLtot(k) + dt*K_DLmin*pi_cVal;
    end

    totalToc = totalToc+toc;
    if k/nSteps >= nextPrint
        fprintf("finished step %i/%i (%.0f%%, %.1fs left)\n",k,nSteps,100*k/nSteps,totalToc/(k/nSteps) - totalToc)
        nextPrint = nextPrint + 0.1;
    end
end

maxD = max(D);
fprintf("Over %.2f days (%.f orbits), stored a maximum of %.2fGb = %.2fGB, downlinked a total of %.2fGb = %.2fGB\n",t_vec(end)/24,nOrbit,maxD/1e9,maxD/8e9,D_DLtot(end)/1e9,D_DLtot(end)/8e9);
if phase_type=="Autodetection"
    avgDataRate = maxD/t_vec(end);
    fprintf("Average data rate is %.2f kbps so time to fill 80%% of storage is %.2f days (%.2f orbits)\n",avgDataRate/1e3, storage_cap/avgDataRate/3600/24,storage_cap/avgDataRate/out.T);
end

%%
figure("Position",[0.5 0.5 16 4]);
hold on;
plot(t_vec/out.T,D/1e9,'b','LineWidth',2);
% yline(storage_cap/1e9);
xregion(DLIntervals(1,:)/out.T,DLIntervals(2,:)/out.T,"FaceColor",[0 1 0]);
xlim('tickaligned');
box on; grid on;
xlabel("# Orbit");
ylabel("Data (Gb)");
leg = legend("Data Stored","Downlink Periods","Location","northoutside");
leg.NumColumns = 2;

exportgraphics(gcf,sprintf("studies/CDHpipeline/figures/dataVolume%s.pdf",phase_type),"ContentType","vector");

figure("Position",[0.5 0.5 16 4]);
plot(t_vec/out.T,dDdt/1e6,'r','LineWidth',1);
ylabel("Total Data Rate (Mbps)");
xregion(DLIntervals(1,:)/out.T,DLIntervals(2,:)/out.T,"FaceColor",[0 1 0]);
xlim('tickaligned');
box on; grid on;
xlabel("# Orbit");
leg = legend("Data Rate","Downlink Periods","Location","northoutside");
leg.NumColumns = 2;

exportgraphics(gcf,sprintf("studies/CDHpipeline/figures/dataRate%s.pdf",phase_type),"ContentType","vector");
