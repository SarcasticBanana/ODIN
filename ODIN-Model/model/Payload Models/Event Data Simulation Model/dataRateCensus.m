%% simulate steady state
clear; clc; close all;
odinPath();

nxSteady = 512;
nySteady = 512;
nx = 2560;
ny = 2560;

tSteadyState = 1500;
[~,steadyState] = eventDataStreamFun(nxSteady, nySteady, -nxSteady, -nySteady, 0, 0, 0, tSteadyState, [], true, "steady_state");
steadyStateUps.V = repmat(steadyState.V,nx/nxSteady,ny/nySteady);
steadyStateUps.V_ref = repmat(steadyState.V_ref,nx/nxSteady,ny/nySteady);
save("model/Payload Models/Event Data Simulation Model/censusNoise/steadyState.mat","steadyStateUps")
%%
tSteadyState = 1;
[~,steadyState] = eventDataStreamFun(nx, ny, -nx, -ny, 0, 0, 0, tSteadyState, steadyStateUps, true, "steady_state");

%%
figure;
histogram(ts(ts<=100),"NumBins",100,"Normalization","pdf");
xlim([0 10]);
%%
discretize(ts,100);

pdfCol   = p_v_qual(:, it);          % or p_v_all(:, it)
probs    = pdfCol .* dv;
% Sample bin indices, then draw uniformly inside each selected bin
% Keep only bins large enough to advance the CDF in double precision
activeBins = find(probs > eps(sum(probs)));
activeProbs = probs(activeBins);
activeProbs = activeProbs / sum(activeProbs);   % renormalize to exact 1

cdfEdges = [0; cumsum(activeProbs)];
cdfEdges(end) = 1;

localIdx = discretize(rand(1), cdfEdges);
binIdx   = activeBins(localIdx);

vSamples = vBins(binIdx)' + rand(1) .* dv(binIdx)


%%
N = 6;

% odd indices are x=0, y=any (with pos x vel)
% even indices are x=any, y=0 (with pos y vel)
x0s = round(rand(1,N)*nx/2+nx/4);
x0s(1:2:end) = 0;
y0s = round(rand(1,N)*ny/2+ny/4);
y0s(2:2:end) = 0;
vMax = 800; % Vmax (km/s) * (focalLength / slantRange) / pixelPitch =approx= 15e3*(0.475/200e3)/4.86e-6
vxs = rand(1,N)*vMax;
vxs(2:2:end) = vxs(2:2:end).*(round(rand(1,N/2))*2-1);
vys = rand(1,N)*vMax;
vys(1:2:end) = vys(1:2:end).*(round(rand(1,N/2))*2-1);

ts = min(abs((nx.*(vxs>0)-x0s)./vxs),abs((ny.*(vys>0)-y0s)./vys));
tfilter = ts<2 | ts>20;
x0s(tfilter) = [];
y0s(tfilter) = [];
vxs(tfilter) = [];
vys(tfilter) = [];
ts(tfilter) = [];
N = nnz(~(tfilter));
disp(['Proceeding with ', num2str(N), ' long-enough events']);

ts = ts+10;
xborder = x0s==0;
x0s(xborder) = -vxs(xborder)*5;
y0s(xborder) = y0s(xborder)-vys(xborder)*5;
yborder = y0s==0;
y0s(yborder) = -vys(yborder)*5;
x0s(yborder) = x0s(yborder)-vxs(yborder)*5;
x0s = round(x0s);
y0s = round(y0s);

figure; quiver(x0s,y0s,vxs,vys);
xline([0,nx]);
yline([0,nx]);

%% for random debris starting positions
Phi0 = 688000;

for i=1:N
    % fprintf("Simulating N=%i",i);
    eventDataStreamFun(nx, ny, x0s(i), y0s(i), vxs(i), vys(i), Phi0, ts(i), steadyStateUps, true, "debris");
end

%% instantaneous data rate
filelist = dir("model/Payload Models/Event Data Simulation Model/census/*.txt");
noisefilelist = dir("model/Payload Models/Event Data Simulation Model/censusNoise/*.txt");

[tCenters, bps] = fitDataRate(nxSteady,nySteady,0.5,noisefilelist(1).name);
steadyStateData.t = tCenters;
steadyStateData.bps = bps;
%%
figure("Position",[0.5 0.5 12 5]);
plot(tCenters,bps/1e6);
grid on; box on;
xlabel("Time (s)");
ylabel("Data Rate (Mbps)");
exportgraphics(gcf,"model/Payload Models/Event Data Simulation Model/noiseWarmupTime.pdf","ContentType","vector");
%%
% plot(steadyStateData.t,steadyStateData.bps/1e6);
for i=1:length(filelist)
    regex = regexp(filelist(i).name,"_x(.+)_y(.+)_vx(.+)_vy(.+)_tsim(.+).txt",'tokens');
    x0post(i) = str2double(regex{1}{1});
    y0post(i) = str2double(regex{1}{2});
    vxpost(i) = str2double(regex{1}{3});
    vypost(i) = str2double(regex{1}{4});
    tspost(i) = str2double(regex{1}{5});

    [tCenters, bps] = fitDataRate(nx,ny,0.2,filelist(i).name);
    debrisData(i).tCenters = tCenters;
    debrisData(i).bps = bps;
end

%%
figure("Position",[0.5 0.5 8 9]); tiledlayout(5,1,"TileSpacing","tight","Padding","compact");
colors = orderedcolors("gem");
for i=1:length(debrisData)
    nexttile; hold on;
    plot(steadyStateData.t,steadyStateData.bps/1e6,'k--');
    plot(tSteadyState+debrisData(i).tCenters,debrisData(i).bps/1e6,'Color',colors(i,:));
    xregion(tSteadyState+[tspost(i)/2+(tspost(i)-10)/2, tspost(i)/2-(tspost(i)-10)/2],'FaceColor',colors(i,:))
    legend("Noise","Debris","In FOV","Location","northeast");
    xlabel("Time (s)");
    ylabel("Data Rate (Mbps)");
    grid on; box on;
    xlim([980 1025]);
end

%%
% filelist = dir("model/Payload Models/Event Data Simulation Model/census/*.txt");
noisefilelist = dir("model/Payload Models/Event Data Simulation Model/censusNoise/*.txt");
try oldSamples = load("eventSamplesNoise.mat"); catch; end
Npost = length(noisefilelist);
dataRate64 = zeros(1,Npost);
dataRate16 = zeros(1,Npost);
detectable = zeros(1,Npost);
x0post = zeros(1,Npost);
y0post = zeros(1,Npost);
vxpost = zeros(1,Npost);
vypost = zeros(1,Npost);
tspost = zeros(1,Npost);

for i=1:Npost
    filepath = [noisefilelist(i).folder,'\',noisefilelist(i).name];
    [dataRate64(i),dataRate16(i)] = txt2binCalc(filepath);
    dataRate64(i) = dataRate64(i)*(2560^2)/(nx*ny);
    dataRate16(i) = dataRate16(i)*(2560^2)/(nx*ny);
    if ~contains(noisefilelist(i).folder,'Noise')
        detectable(i) = AngularRateFun(filepath,"detection");
    end

    regex = regexp(noisefilelist(i).name,"_x(.+)_y(.+)_vx(.+)_vy(.+)_tsim(.+).txt",'tokens');
    x0post(i) = str2double(regex{1}{1});
    y0post(i) = str2double(regex{1}{2});
    vxpost(i) = str2double(regex{1}{3});
    vypost(i) = str2double(regex{1}{4});
    tspost(i) = (str2double(regex{1}{5})+str2double(regex{1}{6}))/2;
end

if exist("oldSamples","var")
    Npost = Npost+oldSamples.Npost;
    dataRate64 = [oldSamples.dataRate64,dataRate64];
    dataRate16 = [oldSamples.dataRate16,dataRate16];
    detectable = [oldSamples.detectable,detectable];
    x0post = [oldSamples.x0post,x0post];
    y0post = [oldSamples.y0post,y0post];
    vxpost = [oldSamples.vxpost,vxpost];
    vypost = [oldSamples.vypost,vypost];
    tspost = [oldSamples.tspost,tspost];
end
% tspost = min(abs((nx.*(vxpost>0)-x0post)./vxpost),abs((ny.*(vypost>0)-y0post)./vypost));

% save model\'Payload Models'\'Event Data Simulation Model'\eventSamples.mat Npost x0post y0post vxpost vypost dataRate detectable tspost
save model\'Payload Models'\'Event Data Simulation Model'\eventSamplesNoise.mat Npost x0post y0post vxpost vypost dataRate64 dataRate16 detectable tspost

%%
close all;
load model\'Payload Models'\'Event Data Simulation Model'\eventSamplesNoise.mat
% data2560 = load("model\Payload Models\Event Data Simulation Model\eventSamplesNoise2560x2560.mat");
% data1000 = load("model\Payload Models\Event Data Simulation Model\eventSamplesNoise1000x1000.mat");
% data500 = load("model\Payload Models\Event Data Simulation Model\eventSamplesNoise500x500.mat");
% data100 = load("model\Payload Models\Event Data Simulation Model\eventSamplesNoise100x100.mat");
% data50 = load("model\Payload Models\Event Data Simulation Model\eventSamplesNoise50x50.mat");

%{
figure;
quiver(x0post,y0post,vxpost,vypost);
grid on;
xline([0,nx])
yline([0,nx])

figure;
histogram(vecnorm([vxpost;vypost]),round(Npost/4));
xlabel("Magnitude of Velocity (px/s)");

figure;
histogram(dataRate64/1e6,round(Npost/4));
xlabel('Data Rate (Mbps)');

detectLog = logical(detectable);
figure; hold on;
scatter(vecnorm([vxpost(detectLog);vypost(detectLog)]),dataRate16(detectLog)/1e6,'b');
scatter(vecnorm([vxpost(~detectLog);vypost(~detectLog)]),dataRate16(~detectLog)/1e6,'r');
grid on;
legend("Detectable","Not Detectable");
xlabel('Magnitude of Velocity (px/s)');
ylabel('Data Rate (Mbps)');
%}

figure; hold on;
if all(~detectLog)
    scatter(tspost,dataRate16/1e6);
else
    scatter(tspost(detectLog),dataRate16(detectLog)/1e6,'b');
    scatter(tspost(~detectLog),dataRate16(~detectLog)/1e6,'r');
    legend("Detectable","Not Detectable");
end
grid on;
xlabel('Simulation Time (s)');
ylabel('Data Rate (Mbps)');

%% calculate time for autodetection script
noisefilelist = dir("model/Payload Models/Event Data Simulation Model/census/*.txt");
N = length(noisefilelist);
Npost = zeros(1,N);

for i=1:N
    filepath = [noisefilelist(i).folder,'\',noisefilelist(i).name];
    rawData = readmatrix(filepath);
    Npost(i) = length(rawData);
    % [dataRate64(i),dataRate16(i),nBits16(i)] = txt2binCalc(filepath);
    % try
    %     % profile on;
        AngularRateFun(filepath,"results");
    %     % profile viewer
    % catch
    % end
end
Ops = nBins*2560*2560*21*21;

%%
function [binCenters,bps] = fitDataRate(nx,ny,tBin,filename)
    rawData = readmatrix(filename);
    % xs = rawData(:,1);
    % ys = rawData(:,2);
    times = rawData(:,4)/1e6;
    % tBin = 0.5;
    binCenters = tBin/2:tBin:times(end)-tBin/2;
    binStarts = 0:tBin:times(end)-tBin;
    bps = zeros(numel(binStarts),1);
    for i=1:numel(binStarts)
        xTimes = times(times>binStarts(i) & times<binStarts(i)+tBin);
        yNs = 1:numel(xTimes);
        [p,~] = polyfit(xTimes,yNs,1);
        bps(i) = p(1)*(2560^2)/(nx*ny)*64;
    end

    % figure; plot(binCenters,dataRate/1e6);
    % grid on;

    % fprintf("Fit to final slope of %.0f events/sec = %.2f Mbps with R^2 = %.6f\n",eventsPerSec,bps/1e6,gof.rsquare);
end

function [bps64,bps16,nBits16] = txt2binCalc(filename)
    % 64-bit encoding
    rawData = readmatrix(filename);
    N = length(rawData);
    nBits = N*64;
    tTot = rawData(end,4)/1e6;
    
    bps64 = nBits/tTot;
    disp(['64-bit Output: ', num2str(bps64/1e6), ' Mbps']);

    % 16-bit encoding
    xs = rawData(:,1);
    ys = rawData(:,2);
    times = rawData(:,4);
    clear rawData;
    
    nBitsTime = 32*numel(unique(times));
    
    reprepYs = numel(find(ys==circshift(ys,1) & ys==circshift(ys,2)));
    repYs = numel(find(ys==circshift(ys,1))) - reprepYs*2;
    uniqueYs = numel(ys)-repYs;
    nBitsY = 16*(uniqueYs - repYs - 2*reprepYs);
    nBitsX = 16*(numel(xs));
    
    nBits16 = nBitsTime + nBitsY + nBitsX;
    bps16 = nBits16/(times(end)/1e6);
    disp(['16-bit Output: ', num2str(bps16/1e6), ' Mbps']);
end