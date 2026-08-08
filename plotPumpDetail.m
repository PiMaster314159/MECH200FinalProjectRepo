function f = plotPumpDetail(cfg, R)
% PLOTPUMPDETAIL  Magnified T-s panels of the pump legs.
%
%   f = plotPumpDetail(cfg, R)
%
% The pumps are invisible on the full size T-s and T-v diagrams, which is
% the correct result rather than a drawing fault. Liquid water is nearly
% incompressible, so a pump moves the state a long way in pressure and
% almost nowhere in entropy or temperature. Measured against the T-s plot
% diagonal the three legs are 0.005%, 0.066% and 0.511% long, so pump 1
% would need roughly a 12000x zoom before it became a visible line.
%
% Exaggerating them would break the drawn-to-scale requirement, so each
% pump gets its own panel at its own scale instead, with the magnification
% labeled on it.
%
% The panels also show something the full size diagrams cannot: every leg
% leans RIGHT. A reversible pump would run straight up the dashed line at
% constant entropy, and the gap between the two is cfg.eta_p being less
% than 1.
%
% Each panel quotes two entropy numbers. ds is the rise per kg through that
% pump, and sigma = f*ds weights it by the fraction of the basis flow the
% pump actually carries. The second one is what R.sigma.pumpN holds, so the
% two should not be mixed up.

P = steamProps();
S = R.states;

% Find the pump legs without assuming where they sit in the table: a pump
% is any consecutive pair of states across which the pressure rises.
n = height(S);
legs = [];
for k = 1:n
    a = k;  b = mod(k, n) + 1;
    if S.P_kPa(b) > S.P_kPa(a) + 1e-6
        legs(end+1,:) = [a b];   %#ok<AGROW>
    end
end
nL = size(legs,1);

% Entropy span of the full T-s diagram, for quoting magnifications against
sFull = max(S.s) - min(S.s);

f = figure('Name','pump detail','Color','w', ...
           'Position',[100 100 340*nL 380]);

for k = 1:nL
    a = legs(k,1);  b = legs(k,2);
    Pa = S.P_kPa(a); Pb = S.P_kPa(b);
    ha = S.h(a);     sa = S.s(a);

    % WHY THIS ONE IS NOT RE-INTEGRATED
    % Everywhere else we rebuild the curve by re-solving at intermediate
    % pressures. That does not work at this zoom. XSteam's own backward
    % equations take over: h_ps(Pa, sa) comes back about 0.08 kJ/kg off the
    % ha it should reproduce exactly, and after dividing by eta_p that
    % shifts the curve by more than the whole entropy change of pump 1. We
    % would be drawing property table round-off.
    %
    % The chord works instead because the pump legs really are straight -
    % measured against their own chords they deviate by 0.00% on all three
    % diagrams, so the two endpoints carry everything there is.
    hb = S.h(b);
    ss = [sa, S.s(b)];
    TT = [S.T_C(a), S.T_C(b)];

    % Ideal path: a reversible pump generates no entropy, so it is exactly
    % vertical. Its exit enthalpy comes straight from the solver's own
    % definition, h_out = h_in + (h_s - h_in)/eta_p rearranged, so no extra
    % property call is needed and nothing can drift.
    hsEnd = ha + cfg.eta_p * (hb - ha);
    ssI = [sa, sa];
    TTI = [S.T_C(a), P.T_ph(Pb, hsEnd)];

    ax = subplot(1, nL, k); hold(ax,'on'); box(ax,'on'); grid(ax,'on');

    plot(ax, ssI, TTI, '--', 'Color',[0.55 0.55 0.55], 'LineWidth',1.4, ...
        'DisplayName','ideal (isentropic)');
    plot(ax, ss, TT, '-', 'Color',[0.47 0.67 0.19], 'LineWidth',2.2, ...
        'DisplayName','actual');
    plot(ax, S.s([a b]), S.T_C([a b]), 'ko', 'MarkerFaceColor','k', ...
        'MarkerSize',5, 'HandleVisibility','off');

    % Pad the window around the leg, taking the ideal path into account so
    % it cannot fall outside the axes
    allS = [ss ssI];  allT = [TT TTI];
    sPad = max(max(allS)-min(allS), 1e-5) * 0.55;
    TPad = max(max(allT)-min(allT), 0.02) * 0.55;
    xlim(ax, [min(allS)-sPad, max(allS)+sPad]);
    ylim(ax, [min(allT)-TPad, max(allT)+TPad]);

    text(ax, S.s(a), S.T_C(a), sprintf('  %d', S.state(a)), ...
        'FontWeight','bold','VerticalAlignment','top');
    text(ax, S.s(b), S.T_C(b), sprintf('  %d', S.state(b)), ...
        'FontWeight','bold','VerticalAlignment','bottom');

    mag = sFull / (max(allS)-min(allS) + 2*sPad);
    title(ax, {sprintf('Pump %d: %.0f to %.0f kPa', k, Pa, Pb), ...
               sprintf('\\rm\\fontsize{8}%.0f\\times zoom on s', mag)});
    xlabel(ax, 's [kJ/kg-K]');
    if k == 1, ylabel(ax, 'T [\circC]'); end
    xticks(ax, linspace(min(allS)-sPad*0.5, max(allS)+sPad*0.5, 3));
    xtickformat(ax, '%.4f');

    % Two entropy figures on purpose. The gap you can actually see is ds,
    % per kg through this pump, while R.sigma.pumpN weights that by the
    % fraction of the basis flow the pump carries. They are different
    % numbers and get quoted in different places.
    wIdeal = hsEnd - ha;
    wReal  = hb    - ha;
    ds     = S.s(b) - sa;
    text(ax, 0.05, 0.94, sprintf([ ...
        '\\Deltas = %.5f kJ/kg-K\n' ...
        '\\sigma = f\\cdot\\Deltas = %.5f\n' ...
        'w_{ideal} = %.2f\nw_{actual} = %.2f kJ/kg'], ...
        ds, S.flowFrac(a)*ds, wIdeal, wReal), ...
        'Units','normalized','FontSize',8,'VerticalAlignment','top');

    if k == nL, legend(ax,'Location','southeast','FontSize',8); end
    hold(ax,'off');
end

sgtitle(f, 'Pump Processes on the T-s Diagram, Magnified');
end
