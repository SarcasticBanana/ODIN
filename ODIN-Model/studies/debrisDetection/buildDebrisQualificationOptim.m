function qualify = buildDebrisQualificationOptim(masterSizeFile, sensorTable)
% Build once before the orbit loop. sensorTable is the corrected readtable output.
% P = qualify(altitudeKm,rangeIndex,speedKmS) returns the qualifying fraction
% of the local 1-5 cm population. Inputs are equal-sized or scalar.
% rangeIndex indexes unique(sensorTable.SlantRange_km) in ascending order.
% speedKmS is apparent transverse speed in the camera frame.
% Diameter fractions are assumed independent of inclination and declination
% within each 10 km altitude bin. Outside the modeled shell P is zero.
    data = readmatrix(masterSizeFile, 'FileType', 'text', 'CommentStyle', '#');
    data = data(isfinite(data(:,1)) & data(:,2) >= 0.01 & data(:,2) < 0.05, :);
    [altitude, ~, ih] = unique(data(:,1));
    [diameter, ~, id] = unique(100 * data(:,2)); % meters to centimeters
    nH = numel(altitude);
    nD = numel(diameter);
    assert(all(accumarray([ih id], 1, [nH nD]) == 1, 'all'), ...
        'MASTER must contain one row per altitude and diameter.');
    density = accumarray([ih id], data(:,end), [nH nD]);
    assert(all(isfinite(density) & density >= 0, 'all') && all(sum(density, 2) > 0), ...
        'Invalid MASTER density or empty altitude bin.');

    % Column j gives the fraction at or above the j-th bin center.
    tail = [fliplr(cumsum(fliplr(density), 2)) ./ sum(density, 2), zeros(nH, 1)];
    firstAtLeast3 = find(diameter >= 3, 1, 'first');
    if isempty(firstAtLeast3)
        firstAtLeast3 = nD + 1;
    end
    fracAtLeast3 = tail(:, firstAtLeast3);

    assert(all(diff(altitude) == 10), 'Expected 10 km MASTER altitude bins.');
    hMin = altitude(1) - 5;
    hMax = altitude(end) + 5;

    [ranges, ~, ir] = unique(sensorTable.SlantRange_km);
    [sensorD, ~, is] = unique(sensorTable.DebrisSize_cm);
    nR = numel(ranges);
    assert(all(accumarray([ir is], 1) == 1, 'all'), 'Expected one sensor configuration.');
    limit = accumarray([ir is], sensorTable.MaxRelativeVel_kms);

    % Interpolate velocity limits across diameter at each supplied range.
    limit = interp1(sensorD, limit.', diameter, 'linear').';
    assert(all(isfinite(limit), 'all') && all(diff(limit, 1, 2) >= 0, 'all'), ...
        'Sensor thresholds must span MASTER diameters and increase with size.');

    % Precompute bounds and exact binary-search iteration count
    limitMin     = limit(:, 1);
    limitMax     = limit(:, end);
    nSearchSteps = ceil(log2(max(1, nD - 1)));

    qualify = @evaluate;

    function [p, pQualSub3, pAllSub3] = evaluate(h, k, v)
        if isscalar(h) || isscalar(k) || isscalar(v)
            template = zeros(size(h + zeros(size(k)) + zeros(size(v))));
            h = h + template;
            k = k + template;
            v = v + template;
        else
            assert(isequal(size(h), size(k)) && isequal(size(h), size(v)));
            template = zeros(size(h));
        end

        assert(all(k >= 1 & k <= nR & k == fix(k), 'all'), ...
            'Expected integer range indices within 1..nR.');
        assert(all(isfinite(v) & v >= 0, 'all'), ...
            'Expected finite nonnegative speed.');

        % Uniform 10 km bin lookup (matches discretize right-edge inclusivity)
        bin = floor((h - hMin) * 0.1) + 1;
        bin(h == hMax) = nH;
        active = isfinite(h) & (bin >= 1) & (bin <= nH);

        bin   = bin(active);
        r     = k(active);
        speed = v(active);

        % Fast-path all-pass (lo = 1) and all-fail (lo = nD + 1) samples
        lo       = ones(size(speed));
        noneQual = speed > limitMax(r);
        lo(noneQual) = nD + 1;

        % Only binary-search samples strictly inside (limitMin, limitMax]
        inMid = ~noneQual & (speed > limitMin(r));
        if any(inMid)
            rMid = r(inMid);
            vMid = speed(inMid);
            rOff = rMid - nR;
            loM  = repmat(2, size(vMid));
            hiM  = repmat(nD, size(vMid));

            for step = 1:nSearchSteps
                mid  = floor(0.5 * (loM + hiM));
                fast = limit(rOff + mid * nR) < vMid;
                loM(fast)  = mid(fast) + 1;
                hiM(~fast) = mid(~fast);
            end
            lo(inMid) = loM;
        end

        p = template;
        p(active) = tail(bin + (lo - 1) * nH);

        if nargout > 1
            pQualSub3 = template;
            pQualSub3(active) = max(0, p(active) - fracAtLeast3(bin));
        end

        if nargout > 2
            pAllSub3 = template;
            pAllSub3(active) = 1 - fracAtLeast3(bin);
        end
    end
end