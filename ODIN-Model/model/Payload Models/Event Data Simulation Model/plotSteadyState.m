clear; clc; close all;
odinPath();

% needs to match dimensions from eventDataStreamFun.m 
nx = 100;
ny = 100;

% faster timestep for earlier, then slower for later once presumed steady state has occured, this can be changed to
% any desired timestep
tEnd = [(0.1:0.1:5)'; (10:10:2000)'];
time_step = diff([0; tEnd]);
nSamples = numel(tEnd);

stats = zeros(nSamples,6);
state = [];

for k = 1:nSamples
    % Each window starts from the previous ones ending state
    [events, state] = eventDataStreamFun( ...
        nx, ny, nx/2, ny/2, 0, 0, 0, time_step(k), 0, state, false);

    V = state.V(:);
    Vref = state.V_ref(:);

    stats(k,1) = mean(V);
    stats(k,2) = mean(Vref);
    stats(k,3) = std(V);
    stats(k,4) = std(Vref);
    stats(k,5) = std(V - Vref);

    % If you want to extract the Events per second for your resolution, multiply by pixel length*pixelheight 
    % (ex: 2560 x 2560 or 1920 x 1080)
    stats(k,6) = size(events,1)/(nx*ny*time_step(k));
    
    fprintf('%.1f seconds\n',tEnd(k));
end


% The time are plotted at each windows midpoint because they describe the mean of the window.
rateTime = tEnd - time_step/2;
panelTitles = {'Mean V', 'Mean V_{ref}', 'Std V', 'Std V_{ref}', ...
               'Std (V - V_{ref})', 'Event Rate per Pixel'};

figure;
tiledlayout(3,2);
for j = 1:6
    nexttile;
    plot(tEnd,stats(:,j),'.-');
    if j == 6
        ylabel('Events/Pixel/Second')
    else
        ylabel('Voltage');
    end
    title(panelTitles{j});
    xlabel('Time (s)');
    grid on;
end
sgtitle('Event Camera Startup');

