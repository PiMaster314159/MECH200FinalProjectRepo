function figs = plotCycle(cfg, R)
% PLOTCYCLE  Draw the P-v, T-v and T-s diagrams for a solved cycle.
%
%   figs = plotCycle(cfg, R)   with R from cycleSolve(cfg)
%
% The whole loop drawn to scale, vapor dome underneath, every state numbered off
% R.states.
%
% No straight lines between states. Every leg gets re-solved at 80 intermediate
% pressures with the same model cycleSolve uses - otherwise the steam generator
% leg cuts across the dome instead of following its isobar.
%
% Legs classified by what the pressure does:
%   constant -> isobaric (steam gen, reheater, condenser, FWH)
%   falling  -> turbine, eta_t at each step
%   rising   -> pump, eta_p at each step
%
% Efficiency applies to the partial process from the leg INLET, not step to
% step. Step to step pulls ~6% more work out of the LP expansion and misses the
% endpoint.
%
% That is the only topology this file knows, so it works for any heater count,
% reheat or not.
%
% Dome crossings get hollow circles. Not states, so not numbered.

P = steamProps();
S = R.states;
n = height(S);

% ===== 1. The vapor dome =================================================
% Two temperature sweeps: spread out down low, packed in tight near critical
% where both sides turn sharply. Even sampling rounds off the top.
Tmin  = 1;
Tfar  = linspace(Tmin, P.Tcrit - 5, 300); % Temps far from crit temp
Tnear = P.Tcrit - logspace(log10(5), log10(0.02), 120); % Temps close to crit temp
Tdome = unique([Tfar, Tnear]); % Combination of the y-values

pd = arrayfun(@(t) P.Psat(t), Tdome); % Transcribe temps to corresponding sat pressures
% Corresponding v and s values to sat pressures
vfd = arrayfun(@(p) P.vf(p), pd);   vgd = arrayfun(@(p) P.vg(p), pd);
sfd = arrayfun(@(p) P.sf(p), pd);   sgd = arrayfun(@(p) P.sg(p), pd);

% Walk up the liquid branch and back down the vapor branch so the dome is one
% continuous curve
domeT = [Tdome, fliplr(Tdome)];
domeP = [pd,    fliplr(pd)];
domeV = [vfd,   fliplr(vgd)];
domeS = [sfd,   fliplr(sgd)];

% ===== 2. The process legs ===============================================
legs = buildLegs(cfg, P, S, R.stateIdx);

% Where each leg crosses the dome, for the hollow markers
cross = findCrossings(P, legs);

% ===== 3. Draw ===========================================================
figs = gobjects(1,3);

% On auto the volume axes stop at 1e-3 and jam the feedwater side against the
% left spine. One extra decade fixes it.
vFloor = 1e-4;

% Legend corners pinned. With the bleeds in there is no corner empty on all
% three, and 'best' kept landing on the condenser line.
figs(1) = drawOne('P-v diagram', ...
    domeV, domeP, legs, 'v', 'P', cross, ...
    'specific volume v [m^3/kg]', 'pressure P [kPa]', true, true, S, ...
    vFloor, 'northeast');

figs(2) = drawOne('T-v diagram', ...
    domeV, domeT, legs, 'v', 'T', cross, ...
    'specific volume v [m^3/kg]', 'temperature T [\circC]', true, false, S, ...
    vFloor, 'northeast');

figs(3) = drawOne('T-s diagram', ...
    domeS, domeT, legs, 's', 'T', cross, ...
    'specific entropy s [kJ/kg-K]', 'temperature T [\circC]', false, false, S, ...
    [], 'northwest');

end

% =========================================================================
function legs = buildLegs(cfg, P, S, sIdx)
% One entry per process, holding the points that make up the curve.
%
% Main loop first: leg k runs state k -> k+1, last one wraps to 1. Then the
% extraction bleeds, which branch off the loop - steam leaves the turbine
% partway down and comes back as the heater exit.

n = height(S);
m = 80;                       % points per leg
legs = struct('P',{},'T',{},'v',{},'s',{},'h',{},'from',{},'to',{},'kind',{});

% Main loop: state k to k+1, last wraps back to 1
pairs = [ (1:n)', [2:n, 1]' ];
kinds = repmat({''}, n, 1);     % blank = main loop, 'bleed' = branch

% One branch per heater. cycleSolve hands us the row pairs
for i = 1:numel(sIdx.ext)
    if ~isnan(sIdx.ext(i)) && ~isnan(sIdx.fwhExit(i))
        pairs(end+1,:) = [sIdx.ext(i), sIdx.fwhExit(i)];  %#ok<AGROW>
        kinds{end+1}   = 'bleed';                         %#ok<AGROW>
    end
end

for k = 1:size(pairs,1)
    a = pairs(k,1);             % leg starts here
    b = pairs(k,2);             % and ends here

    Pa = S.P_kPa(a);  Pb = S.P_kPa(b);  % pressure decides which case
    ha = S.h(a);      hb = S.h(b);
    sa = S.s(a);

    if abs(Pa - Pb) < 1e-6
        % Isobaric. Sweeping h at fixed P walks through the dome and out the
        % other side. Bleeds are isobaric too, named separately only so they
        % draw dashed.
        if isempty(kinds{k}), kind = 'isobaric'; else, kind = kinds{k}; end
        pp = Pa * ones(1,m);
        hh = linspace(ha, hb, m);       % walk h, hold P

    elseif Pb < Pa
        % Turbine. eta_t applied to the partial expansion at each step
        kind = 'turbine';
        pp = linspace(Pa, Pb, m);
        hh = zeros(1,m);
        for i = 1:m
            hs = P.h_ps(pp(i), sa);             % ideal enthalpy here
            hh(i) = ha - cfg.eta_t * (ha - hs); % real drop is eta_t of it
        end

    else
        % Pump. Same idea but a real pump costs MORE, so divide by eta_p
        kind = 'pump';
        pp = linspace(Pa, Pb, m);
        hh = zeros(1,m);
        for i = 1:m
            hs = P.h_ps(pp(i), sa);             % ideal enthalpy here
            hh(i) = ha + (hs - ha) / cfg.eta_p; % real rise costs more
        end
    end

    % Built as (P,h), so T, s and v cannot disagree with each other
    legs(end+1).P = pp;                                       %#ok<AGROW>
    legs(end).h    = hh;
    legs(end).T    = arrayfun(@(p,h) P.T_ph(p,h), pp, hh);    % for T-s, T-v
    legs(end).s    = arrayfun(@(p,h) P.s_ph(p,h), pp, hh);    % for T-s
    legs(end).v    = arrayfun(@(p,h) P.v_ph(p,h), pp, hh);    % for P-v, T-v
    legs(end).from = a;
    legs(end).to   = b;
    legs(end).kind = kind;      % decides color and line style when drawn
end
end

% =========================================================================
function cross = findCrossings(P, legs)
% Where a leg passes through the saturated liquid or vapor line. Check every
% leg, not just isobaric ones - a turbine leg ending wet crossed in partway
% down.

cross = struct('P',{},'T',{},'v',{},'s',{});

% A leg that STARTS on the dome edge is not crossing it. Pump inlets and heater
% exits are saturated liquid, so h sits exactly on hf and round-off in the first
% step drew a false crossing. Make it clear the edge by hTol on both sides. Real
% crossings are several kJ/kg wide so they survive.
hTol = 0.1;     % kJ/kg

for k = 1:numel(legs)
    L = legs(k);
    for i = 1:numel(L.h)-1
        p = L.P(i);
        hf = P.hf(p);  hg = P.hg(p);    % the two dome edges at this P
        for hEdge = [hf hg]
            % Straddles the edge, and clears it both sides?
            if abs(L.h(i) - hEdge) > hTol && abs(L.h(i+1) - hEdge) > hTol ...
                    && (L.h(i) - hEdge) * (L.h(i+1) - hEdge) < 0
                % Linear interp is plenty - it is a marker, not a number
                f = (hEdge - L.h(i)) / (L.h(i+1) - L.h(i));
                cross(end+1).P = L.P(i) + f*(L.P(i+1)-L.P(i));  %#ok<AGROW>
                cross(end).T   = L.T(i) + f*(L.T(i+1)-L.T(i));
                cross(end).v   = L.v(i) + f*(L.v(i+1)-L.v(i));
                cross(end).s   = L.s(i) + f*(L.s(i+1)-L.s(i));
            end
        end
    end
end
end

% =========================================================================
function f = drawOne(name, domeX, domeY, legs, fx, fy, cross, ...
                     xlab, ylab, logx, logy, S, xFloor, legLoc)
% Draws one diagram. fx/fy name which leg field goes on which axis, so the same
% code does all three.

f = figure('Name', name, 'Color', 'w');
ax = axes(f); hold(ax, 'on'); box(ax, 'on');

% Dome first so the process lines sit on top of it
plot(ax, domeX, domeY, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2, ...
    'DisplayName', 'vapor dome');

% Work devices get their own color, bleeds dashed since they branch off
col = struct('isobaric',[0.85 0.33 0.10], ...   % heat exchangers
             'turbine', [0.00 0.45 0.74], ...   % work out
             'pump',    [0.47 0.67 0.19], ...   % work in
             'bleed',   [0.49 0.18 0.56]);      % branches off the loop
sty = struct('isobaric','-','turbine','-','pump','-','bleed','--');
nameOf = struct('isobaric','isobaric','turbine','turbine', ...
                'pump','pump','bleed','extraction bleed');

% Several legs of each kind, so only the first gets a legend entry - otherwise
% the legend fills the figure
shown = struct('isobaric',false,'turbine',false,'pump',false,'bleed',false);
for k = 1:numel(legs)
    L = legs(k);
    if shown.(L.kind)
        nm = '';  vis = 'off';
    else
        nm = nameOf.(L.kind);  vis = 'on';  shown.(L.kind) = true;
    end
    plot(ax, L.(fx), L.(fy), sty.(L.kind), 'Color', col.(L.kind), ...
        'LineWidth', 1.6, 'DisplayName', nm, 'HandleVisibility', vis);
end

% Dome crossings - drawn because the diagrams need them, not numbered
if ~isempty(cross)
    plot(ax, [cross.(fx)], [cross.(fy)], 'o', 'MarkerSize', 5, ...
        'MarkerEdgeColor', [0.3 0.3 0.3], 'MarkerFaceColor', 'w', ...
        'LineWidth', 1, 'DisplayName', 'dome crossing');
end

% Legs and the states table spell the P and T columns differently
tcol = @(f) subsref(struct('P','P_kPa','T','T_C','v','v','s','s'), ...
                    substruct('.', f));
sx = S.(tcol(fx));  sy = S.(tcol(fy));
plot(ax, sx, sy, 'ko', 'MarkerSize', 5, 'MarkerFaceColor', 'k', ...
    'DisplayName', 'states');

if logx, set(ax,'XScale','log'); end
if logy, set(ax,'YScale','log'); end

% Widen the left. Has to be BEFORE placeLabels, which normalizes against the
% final limits
if ~isempty(xFloor)
    xl = xlim(ax);
    xlim(ax, [xFloor, xl(2)]);
end

% Number the states. Several sit on top of each other, so a fixed offset would
% stack the numbers
placeLabels(ax, sx, sy, S.state, logx, logy);

grid(ax, 'on');
xlabel(ax, xlab); ylabel(ax, ylab);
title(ax, name);
legend(ax, 'Location', legLoc);
hold(ax, 'off');
end

% =========================================================================
function placeLabels(ax, x, y, nums, logx, logy)
% Puts a number by each state without letting them pile up.
%
% Works in NORMALIZED coords, 0-1 across the box, since that is the only space
% where "these two overlap" means anything - volume spans five orders of
% magnitude. Try positions further and further out, take the first one clear of
% the labels already placed and of every state marker.

xl = xlim(ax);  yl = ylim(ax);
to  = @(v, lim, isLog) norml(v, lim, isLog);     % data -> 0-1
from = @(u, lim, isLog) denorm(u, lim, isLog);   % 0-1 -> data

nx = to(x, xl, logx);   ny = to(y, yl, logy);    % states in 0-1 space

ang = deg2rad([45 315 135 225 90 270 0 180]);  % directions, in order
rad = [0.045 0.075 0.105 0.140];               % how far out

placedX = [];  placedY = [];
for i = 1:numel(x)
    best = [nx(i)+0.032, ny(i)+0.028];   % fallback if nothing is clear
    for r = rad
        found = false;
        for a = ang
            cx = nx(i) + r*cos(a);
            cy = ny(i) + r*sin(a);
            if cx < 0.02 || cx > 0.98 || cy < 0.02 || cy > 0.98
                continue                  % keep labels inside the axes
            end
            % Clear of other labels and of every state marker?
            okLab = isempty(placedX) || ...
                min(hypot(placedX-cx, placedY-cy)) > 0.050;
            okPts = min(hypot(nx-cx, ny-cy)) > 0.028;
            if okLab && okPts
                best = [cx cy];  found = true;  break
            end
        end
        if found, break, end
    end
    placedX(end+1) = best(1);  %#ok<AGROW>
    placedY(end+1) = best(2);  %#ok<AGROW>

    text(ax, from(best(1), xl, logx), from(best(2), yl, logy), ...
        sprintf('%d', nums(i)), 'FontSize', 9, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'Clipping', 'on');
end
end

function u = norml(v, lim, isLog)
if isLog
    u = (log10(v) - log10(lim(1))) / (log10(lim(2)) - log10(lim(1)));
else
    u = (v - lim(1)) / (lim(2) - lim(1));
end
end

function v = denorm(u, lim, isLog)
if isLog
    v = 10.^(log10(lim(1)) + u*(log10(lim(2)) - log10(lim(1))));
else
    v = lim(1) + u*(lim(2) - lim(1));
end
end