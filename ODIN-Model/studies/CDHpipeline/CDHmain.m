clear; close all; clc;

odinPath;

%% orbit
cfg = config();
cfg.h = 600;                  % Your chosen altitude [km]
cfg.ode.dtOut = 60;
% nOrbit = 10;
nOrbit = 150; % 10 days
out = propagate(cfg, nOrbit);     % Ale's orbit calculation
N = length(out.t);

%% data rates
noiseSteadyState = load('model/Payload Models/Event Data Simulation Model/censusNoise/steadyState.mat');
nx = 2560;
ny = 2560;
% uncomment to generate new noise data (longer is better but will take more time)
% [events,~] = eventDataStreamFun(nx, ny, -nx, -ny, 0, 0, 0, 10, noiseSteadyState.steadyStateUps, false);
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
storage_cap = 0.8*256e9*64; % [b] Upper bound on storage SD card (80% of 256GB)
recollect_threshold = 0; % [b] Describes threshold required during calibration to start re-collecting data after SD card fills up.

% dt = 0.5;
dt = 10;

phase_type = "Calibrate";

t_vec = (0:dt:out.t(end))';
nSteps = numel(t_vec);
D = zeros(nSteps, 1);
dDdt = zeros(nSteps,1);
D_DLtot = zeros(nSteps,1);

totalToc = 0;
nextPrint = 0.1;
for k = 1:nSteps
    tic;
    DLIdx = any(arrayfun(@(i) t_vec(k)>=DLIntervals(1,i) & t_vec(k)<=DLIntervals(2,i),1:width(DLIntervals)));

    R_payload = randn*dataRate.std+dataRate.mean * double(~DLIdx);

    pi_cVal = pi_c();
    % only downlink data that you can downlink
    K_DLmin = min(D(k) + 1/pi_cVal*(R_GNC+R_EPS+R_Struct),K_DL) * double(DLIdx);

    % disp(num2str(t));

    % if t>5797
    %     keyboard;
    % end
    dDdt(k) = 1/pi_cVal*(R_payload+R_GNC+R_EPS+R_Struct) - K_DLmin;

    if k < nSteps
        D(k+1) = max(D(k) + dt*dDdt(k), 0);   % stored data can't go negative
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

%%
figure("Position",[0.5 0.5 16 4]);
hold on;
plot(t_vec/out.T,D/1e9,'b','LineWidth',2);
ylabel("Data (Gb)");
xregion(DLIntervals(1,:)/out.T,DLIntervals(2,:)/out.T,"FaceColor",[0 1 0]);
xlim('tickaligned');
box on; grid on;
xlabel("# Orbit");
leg = legend("Data Stored","Downlink Periods","Location","northoutside");
leg.NumColumns = 2;

exportgraphics(gcf,"studies/CDHpipeline/figures/dataVolumeCalibration.pdf","ContentType","vector");

figure("Position",[0.5 0.5 16 4]);
plot(t_vec/out.T,dDdt/1e6,'r','LineWidth',1);
ylabel("Total Data Rate (Mbps)");
xregion(DLIntervals(1,:)/out.T,DLIntervals(2,:)/out.T,"FaceColor",[0 1 0]);
xlim('tickaligned');
box on; grid on;
xlabel("# Orbit");
leg = legend("Data Rate","Downlink Periods","Location","northoutside");
leg.NumColumns = 2;

exportgraphics(gcf,"studies/CDHpipeline/figures/dataRateCalibration.pdf","ContentType","vector");
