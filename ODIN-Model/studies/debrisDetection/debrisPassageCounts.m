%% Expected detections by diameter, following debrisRatesMain's ten-day section
% Run in the same workspace. Reuses its reference grid, fit, sensor table,
% mission phase, and already-buffered missionDL. All times are seconds.
% This script handles one spacecraft. The independent reports retain raw
% MASTER diameter centers, daily reporting bands, and the five-year projection.
passageModel = makePassageModel(rawSensorData, sizeFile, Rs, alpha);
passageModel.mu = cfg.mu;
passageModel.Re = cfg.Re;
passageModel.density = densInterp;
passageModel.fit = thetaHat;
passageModel.inc = incs(:).';
passageModel.camera = QRTN;
% Group the existing 9x9 angular cells into 3x3 equal-area image tiles.
% Set tileStride=1 to compare against all original 9x9 samples.
tileStride = 3;
assert(mod(tileStride,2)==1 && mod(nXi,tileStride)==0 && mod(nEta,tileStride)==0);
mid = (tileStride+1)/2;
rayIds = reshape(1:nXi*nEta,nXi,nEta);
rayIds = rayIds(mid:tileStride:end,mid:tileStride:end);
passageModel.rays = uRTN_mat(:,rayIds(:));
passageModel.grid = size(rayIds);
% Trapezoid integration on the supplied, potentially nonuniform range nodes.
passageModel.dr = diff([Rs(1); (Rs(1:end-1)+Rs(2:end))/2; Rs(end)]);

science = scienceIntervals(tMission(1),tMission(end),missionDL);
% For each restart, find its two bracketing reference phases.
[phase,ord] = unique(mod(uDeg(:),360),'sorted');
assert(numel(phase)>=3 && max(diff([phase;phase(1)+360]))<3*median(diff(phase)));
periodicPhase = [phase(end)-360; phase; phase(1)+360];
refIndices = [numel(phase); (1:numel(phase)).'; 1];
restartPhase = mod(interp1(tProp,phaseProp,science(:,1)),360);
left = discretize(restartPhase,periodicPhase);
rightWeight = (restartPhase-periodicPhase(left))./diffAt(periodicPhase,left);
passageTau = passageModel.tau; % [range, MASTER diameter]
nRange = size(passageTau,1);
nSize = size(passageTau,2);
passageRateRef = zeros(numel(phase),nRange,nSize);
restartCounts = zeros(size(science,1),nRange,nSize);
% A previous science interval can already have detected this same passage
% only if it was long enough for this range/diameter. Its latest possible
% qualifying entry was previousEnd - tau.
ageLimit = inf(size(restartCounts));
lastEligibleEnd = -inf(nRange,nSize);
for j = 1:size(science,1)
    ageLimit(j,:,:) = science(j,1)-lastEligibleEnd+passageTau;
    eligible = diff(science(j,:)) >= passageTau;
    lastEligibleEnd(eligible) = science(j,2);
end
for qRef = 1:numel(phase)
    weights = (refIndices(left)==qRef).*(1-rightWeight) + ...
              (refIndices(left+1)==qRef).*rightWeight;
    selected = find(weights>0);
    [rate,recovery] = passageSnapshot(passageModel,out,ord(qRef), ...
        ageLimit(selected,:,:),diff(science(selected,:),1,2));
    passageRateRef(qRef,:,:) = rate;
    restartCounts(selected,:,:) = restartCounts(selected,:,:) + ...
        recovery .* reshape(weights(selected),[],1,1);
end
dailyBySize = integratePassages(phase,passageRateRef,passageTau, ...
    tMission,uMission,science,restartCounts);
dailyDiameterReport = array2table(dailyBySize,'VariableNames', ...
    compose("D_%03d_hundredths_cm",round(100*passageModel.diameter)));
dailyDiameterReport = addvars(dailyDiameterReport,(1:size(dailyBySize,1)).', ...
    'Before',1,'NewVariableNames','Day');
edgesCm = [1 1.5 2.5 3 5];
bandIndex = discretize(passageModel.diameter,edgesCm);
bandMatrix = double(bandIndex(:)==(1:4));
dailyBands = dailyBySize*bandMatrix;
dailyDetectionReport = array2table(dailyBands,'VariableNames', ...
    {'D1_to_1p5','D1p5_to_2p5','D2p5_to_3','D3_to_5'});
dailyDetectionReport = addvars(dailyDetectionReport,dailyDiameterReport.Day, ...
    'Before',1,'NewVariableNames','Day');
dailyDetectionReport.Total = sum(dailyBands,2);
meanDaily = sum(dailyBands,1).' / ((tMission(end)-tMission(1))/86400);
missionDetectionReport = table(["1 <= D < 1.5";"1.5 <= D < 2.5"; ...
    "2.5 <= D < 3";"3 <= D < 5";"All 1 <= D < 5"], ...
    [meanDaily;sum(meanDaily)],'VariableNames',{'Diameter_cm','MeanPerDay'});
missionDetectionReport.ExpectedFiveYear = 5*365.25*missionDetectionReport.MeanPerDay;
disp(dailyDetectionReport)
disp(missionDetectionReport)

function m = makePassageModel(sensor,sizeFile,r,alpha)
    data = readmatrix(sizeFile,'FileType','text','CommentStyle','#');
    data = data(isfinite(data(:,1)) & data(:,2)>=0.01 & data(:,2)<0.05,:);
    [h,~,ih] = unique(data(:,1));
    [d,~,id] = unique(100*data(:,2));
    assert(all(accumarray([ih id],1)==1,'all') && all(diff(h)==10));
    density = accumarray([ih id],data(:,end));
    assert(all(density>=0,'all') && all(sum(density,2)>0));
    m.fraction = density./sum(density,2);
    m.edges = [h-5;h(end)+5];
    m.diameter = d(:).';
    [ranges,~,ir] = unique(sensor.SlantRange_km);
    [ds,~,ic] = unique(sensor.DebrisSize_cm);
    assert(isequal(ranges,r(:)) && all(accumarray([ir ic],1)==1,'all'));
    tau = accumarray([ir ic],sensor.MinResidenceTime_s);
    assert(all(tau>0 & isfinite(tau),'all') && all(ranges>0));
    % Log-linear interpolation in log diameter passes through Hunter's rows
    % and follows the nearly inverse-square time dependence between them.
    m.tau = exp(interp1(log(ds),log(tau.'),log(d),'linear')).';
    assert(all(isfinite(m.tau),'all'));
    assert(all(abs(sensor.HFOV_deg-rad2deg(2*alpha))<1e-6));
    m.range = ranges;
    m.width = 2*ranges*tan(alpha);
end

function live = scienceIntervals(a,b,off)
    off = sortrows(off,1);
    live = zeros(0,2);
    cursor = a;
    for k=1:size(off,1)
        l=max(a,off(k,1)); r=min(b,off(k,2));
        if r<=l, continue; end
        if l>cursor, live(end+1,:)=[cursor l]; end %#ok<AGROW>
        cursor=max(cursor,r);
    end
    if cursor<b, live(end+1,:)=[cursor b]; end
end

function v=diffAt(x,k)
    v=x(k+1)-x(k);
end

function [rate,rec] = passageSnapshot(m,out,it,ages,liveLength)
    % Each original angular cell supplies a local density and velocity.
    % Use its exterior edge only for new entries, and its area for restarts.
    [nr,nd]=size(m.tau);
    rec=zeros(size(ages,1),nr,nd);
    rate=zeros(nr,nd);
    r=out.r(:,it); v=out.v(:,it);
    er=r/norm(r); en=out.hvec(:,it)/norm(out.hvec(:,it));
    rot=[er cross(en,er) en];
    camera=rot*m.camera;
    omega=cross(r,v)/dot(r,r);
    inc=m.inc;
    pars=reshape(m.fit(2:end),5,[]);
    gi=exp(-0.5*((inc(:)-pars(2,:))./pars(3,:)).^2);
    nx=m.grid(1); ny=m.grid(2);
    for cellID=1:nx*ny
        [ix,iy]=ind2sub([nx ny],cellID);
        edgeX=(ix==1 || ix==nx); edgeY=(iy==1 || iy==ny);
        if ~edgeX && ~edgeY && isempty(liveLength), continue; end
        ray=rot*m.rays(:,cellID);
        for k=1:nr
            s=m.range(k); pos=r+s*ray; radius=norm(pos);
            h=radius-m.Re;
            if h<605 || h>995, continue; end
            radial=pos/radius; dec=asin(radial(3));
            rho=m.density(h,dec);
            if ~isfinite(rho) || rho<=0, continue; end
            ih=discretize(h,m.edges);
            if isnan(ih), continue; end
            feasible=sin(inc)>abs(sin(dec));
            if ~any(feasible), continue; end
            ii=inc(feasible).';
            gh=exp(-0.5*((h-pars(4,:))./pars(5,:)).^2);
            prob=(m.fit(1)+gi(feasible,:)*(pars(1,:).*gh).') ./ ...
                sqrt(max(1e-4,sin(ii).^2-sin(dec)^2));
            if sum(prob)<=0, continue; end
            prob=prob/sum(prob);
            east=cross([0;0;1],radial); east=east/norm(east);
            north=cross(radial,east);
            vc=sqrt(m.mu/radius);
            ve=vc*cos(ii)/cos(dec);
            vn=sqrt(max(0,vc^2-ve.^2));
            common=east*ve.'-v-cross(omega,s*ray);
            vel=[common+north*vn.',common-north*vn.'];
            % Orthogonal sky projection followed by camera X/Y components.
            vel=vel-ray*(ray.'*vel);
            vx=(camera(:,1).'*vel).'; vy=(camera(:,2).'*vel).';
            weight=0.5*rho*m.dr(k)*[prob;prob];
            fraction=m.fraction(ih,:);
            L=m.width(k); tau=m.tau(k,:);
            x0=L*(ix-1)/nx; x1=L*ix/nx;
            y0=L*(iy-1)/ny; y1=L*iy/ny;
            dx=vx.*tau; dy=vy.*tau;
            if edgeX
                inward=max(0,vx*(2*(ix==1)-1));
                lengthY=overlap(y0,y1,-dy,L-dy);
                rate(k,:)=rate(k,:)+fraction.*((weight.*inward).' * ...
                    (lengthY.*(abs(dx)<=L)));
            end
            if edgeY
                inward=max(0,vy*(2*(iy==1)-1));
                lengthX=overlap(x0,x1,-dx,L-dx);
                rate(k,:)=rate(k,:)+fraction.*((weight.*inward).' * ...
                    (lengthX.*(abs(dy)<=L)));
            end
            if isempty(liveLength), continue; end
            % At restart, a point must remain inside for the next tau.
            xa=max(x0,-dx); xb=min(x1,L-dx);
            ya=max(y0,-dy); yb=min(y1,L-dy);
            area=max(0,xb-xa).*max(0,yb-ya);
            allRecovery=weight.'*area;
            for j=1:numel(liveLength)
                age=reshape(ages(j,k,:),1,nd);
                eligible=liveLength(j)>=tau;
                val=allRecovery;
                % Remove trajectories already present early enough to have
                % qualified in a previous uninterrupted observing interval.
                cols=find(isfinite(age) & eligible & ...
                    age <= L/min(max(abs(vx),abs(vy))));
                if ~isempty(cols)
                    backX=vx.*age(cols); backY=vy.*age(cols);
                    same=overlap(xa(:,cols),xb(:,cols),backX,L+backX).* ...
                         overlap(ya(:,cols),yb(:,cols),backY,L+backY);
                    val(cols)=max(0,val(cols)-weight.'*same);
                end
                add=val.*fraction.*eligible;
                rec(j,k,:)=rec(j,k,:)+reshape(add,1,1,nd);
            end
        end
    end
end

function len=overlap(a,b,c,d)
    len=max(0,min(b,d)-max(a,c));
end

function daily=integratePassages(phase,rate,tau,t,u,live,recovery)
    % Integrate in batches of one diameter/range. Entry bounds are shifted
    % by tau; completion at midnight belongs to the following day.
    t=t(:); u=u(:);
    nDay=ceil((t(end)-t(1))/86400);
    dayEdges=min(t(end),t(1)+(0:nDay)'*86400);
    daily=zeros(nDay,size(tau,2));
    knots=[phase(end)-360;phase;phase(1)+360];
    if isempty(live), return; end
    % tMission already contains reference-profile and propagation knots.
    seg=discretize(u,knots);
    f=(u-knots(seg))./diffAt(knots,seg);
    dt=diff(t);
    for d=1:size(tau,2)
        for k=1:size(tau,1)
            dwell=tau(k,d);
            profile=rate([end 1:end 1],k,d);
            y=profile(seg)+(profile(seg+1)-profile(seg)).*f;
            area=[0;cumsum(dt.*(y(1:end-1)+y(2:end))/2)];
            completed=live(:,1)+dwell;
            for day=1:nDay
                lo=max(live(:,1),dayEdges(day)-dwell);
                hi=min(live(:,2)-dwell,dayEdges(day+1)-dwell);
                use=hi>lo;
                count=sum(primitive(hi(use),t,y,area)-primitive(lo(use),t,y,area));
                restartDay=completed>=dayEdges(day) & completed<dayEdges(day+1);
                if day==nDay, restartDay=restartDay | completed==t(end); end
                daily(day,d)=daily(day,d)+count+sum(recovery(restartDay,k,d));
            end
        end
    end
end

function v=primitive(x,t,y,area)
    % Exact primitive within a piecewise-linear rate interval.
    i=discretize(x,t); z=x-t(i);
    v=area(i)+z.*(y(i)+0.5*z.*(y(i+1)-y(i))./(t(i+1)-t(i)));
end
