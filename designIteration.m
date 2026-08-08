%% MECH 200 final project - how we got to the final design
% Every number established in cycleConfig.m came from iteration using this
% script. Each stage in this script starts from the cycle we had at the end of
% the last stage and changes exactly ONE thing.
%
% The big finding: almost none of the values we control are optima. The cycle
% wants more pressure and more temperature basically forever, so nearly every
% number in the config is a LIMIT we imposed rather than a peak we climbed to.
% Exceptions are the reheat and extraction pressures, which DO have interior
% optima - Stages 7 and 6.
%
% We are after the SHAPE of the cycle here: how each variable moves it, which
% limit stops it, what the arrangement should be. Coarse sweeps and standard
% design rules, nothing claimed optimal to four decimals. runStudy.m does the
% fine-tuning.
%
% Run sections individually (ctrl+enter).
clear; clc;

%% ---- Stage 0: simple Rankine cycle -------------------------------------
% Textbook Rankine, four components: pump, steam generator, turbine, condenser.
% No superheat, no reheat, no feedwater heating. Saturated vapor into the
% turbine, steam generator pressure picked as a round number.
%
% Something we could draw on day one. Every later stage fixes something wrong
% with it.

P  = steamProps();

% Just under 10 MPa on purpose. XSteam only defines its high temperature region
% (800-2000 degC) BELOW 10 MPa, so at exactly 10000 the Stage 1 sweep dies at
% 800 degC and never reaches the reservoir.
Psg0 = 9000;

% Dry saturated vapor into the turbine. Nudged just past Tsat because h_pT is
% ambiguous exactly on the saturation line - it cannot tell which side of the
% dome we mean and hands back NaN.
Tsat0 = P.Tsat(Psg0);

cfg0 = cycleConfig('Psg',Psg0, 'Tmax',Tsat0+0.1, 'Pext',[], 'Prh',[]);
R0   = cycleSolve(cfg0);

fprintf('STAGE 0 - simple Rankine, saturated vapor into turbine\n');
fprintf('  Psg    = %.0f kPa\n', Psg0);
fprintf('  Tmax   = %.1f degC (= Tsat at Psg, so no superheat)\n', Tsat0);
fprintf('  Pcond  = %.3f kPa (= Psat at the %.0f degC cold reservoir)\n', ...
    cfg0.Pcond, cfg0.TL_C);
fprintf('  eta_t  = %.2f, eta_p = %.2f (set by the assignment)\n', ...
    cfg0.eta_t, cfg0.eta_p);
fprintf('  eta    = %.4f\n', R0.eta);
fprintf('  x_exit = %.4f  <-- %.0f%% of the turbine exhaust is liquid water\n', ...
    R0.x_exit, 100*(1-R0.x_exit));
fprintf('  states = %d   <-- assignment needs at least 9\n', height(R0.states));

% Two problems jump out. State count does not meet the requirement, and 28%
% moisture is a real physical problem - the textbook wants 90% quality at
% turbine exit. Stage 3 deals with the second one.

%% ---- Stage 1: add superheat, then look for a reason to stop ------------
% Superheat raises the average temperature of heat addition, so efficiency
% should go up. Question is how much, and nothing so far tells us where to stop
% short of the 1950 degC reservoir. Sweep Tmax and look for a peak.

% Start clear of Tsat, not a fixed 300 degC. Below saturation h_pT hands back
% compressed LIQUID, which gives a garbage first point and a kink where the
% sweep crosses into steam. Rounded to 50 so the readouts below land on real
% sweep values.
Tsweep  = ceil((Tsat0 + 5)/50)*50 : 50 : 1950;
etaT    = nan(size(Tsweep));
xT      = nan(size(Tsweep));
for n = 1:numel(Tsweep)
    r = cycleSolve(cycleConfig('Psg',Psg0,'Tmax',Tsweep(n),'Pext',[],'Prh',[]));
    if r.ok
        etaT(n) = r.eta; 
        xT(n) = r.x_exit; 
    end
end

figure('Name','stage 1 - superheat');
yyaxis left;  plot(Tsweep, 100*etaT, 'LineWidth',1.5); ylabel('\eta_{th} [%]');
yyaxis right; plot(Tsweep, xT, '--'); ylabel('x_{exit}');
xlabel('T_{max} [degC]'); grid on;
title('Efficiency and Exhaust Quality vs Superheat Temperature');

fprintf('\nSTAGE 1 - superheat sweep at Psg = %.0f kPa\n', Psg0);
fprintf('  Tmax  600 degC:  eta = %.4f\n', etaT(Tsweep==600));
fprintf('  Tmax 1200 degC:  eta = %.4f\n', etaT(Tsweep==1200));
fprintf('  monotonic increasing? %d\n', all(diff(etaT(~isnan(etaT))) > 0));

% No peak. Efficiency climbs all the way to the reservoir and would keep going
% if the reservoir were hotter - both laws are satisfied fine with a 1900 degC
% turbine inlet.
%
% No interior optimum means the limit CANNOT be thermodynamic, so we impose a
% materials one. Moran and Shapiro put the turbine inlet ceiling around 620
% degC.
%
% As such, cfg.Tmax = 620 is a MATERIALS limit, cited in the assumptions list.
% Not a result, and we do not present it as one.

%% ---- Stage 2: raise steam generator pressure, and watch the exhaust ----
% Same logic, next variable. Raising Psg raises Tsat, which raises the average
% temperature of heat addition, so efficiency should improve again.

% Tmax and the floor come from the config, not typed here, so this sweep and the
% reheated one in Stage 4 run at the same temperature. They end up on the same
% axes.
cfgD = cycleConfig();

PsgSweep = 1000:500:22000;
etaP = nan(size(PsgSweep));  xP = nan(size(PsgSweep));
for n = 1:numel(PsgSweep)
    r = cycleSolve(cycleConfig('Psg',PsgSweep(n),'Tmax',cfgD.Tmax, ...
        'Pext',[],'Prh',[]));
    if r.ok, etaP(n) = r.eta; xP(n) = r.x_exit; end
end

figure('Name','stage 2 - steam generator pressure');
yyaxis left;  plot(PsgSweep, 100*etaP, 'LineWidth',1.5); ylabel('\eta_{th} [%]');
yyaxis right; plot(PsgSweep, xP, '--'); ylabel('x_{exit}');
yline(cfgD.xmin, '--', 'LineWidth',2.2, 'Color',[0.2 0.2 0.2]);
xlabel('P_{sg} [kPa]'); grid on;
title('Efficiency and Exhaust Quality vs Steam Generator Pressure');

fprintf('\nSTAGE 2 - steam gen pressure sweep at Tmax = %g degC\n', cfgD.Tmax);
for psg = [2000 8000 12000 16000 22000]
    i = find(PsgSweep == psg);
    fprintf('  Psg = %5d kPa:  eta = %.4f   x_exit = %.4f\n', psg, etaP(i), xP(i));
end

% Efficiency still climbs, but the exhaust gets wetter the whole way: 0.98 at 2
% MPa down to 0.84 at 22 MPa. We did not put that tradeoff in, it falls out of
% the dome - higher Psg starts the expansion further left, so it ends up deeper
% inside.
%
% This is where moisture became unavoidable.

%% ---- Stage 3: Exploring exhaust quality --------------------------------
% Neither law forbids a wet exhaust - Stage 0 ran at x = 0.72 and every check in
% cycleSolve passed. The limit is mechanical: wet steam erodes the last stage
% blades.
%
% Textbook gives 0.9 as the accepted floor, so we take it. An ASSUMPTION from
% outside, not something our model produced, so it needs a citation. Stage 9
% checks how much the finished design leans on it.

fprintf('\nSTAGE 3 - where the no-reheat cycle runs out of room\n');
iBad = find(xP < cfgD.xmin, 1);     % first sweep point under the floor
fprintf('  x_exit drops below %.2f at Psg = %.0f kPa\n', ...
    cfgD.xmin, PsgSweep(iBad));
fprintf('  so without reheat we cannot get past about %.1f MPa.\n', ...
    PsgSweep(iBad)/1000);

%% ---- Stage 4: reheat, and how far it lets the steam gen pressure go ------
% Stage 2 leaves us stuck: we want high Psg, but high Psg soaks the exhaust.
% Reheat gets around it - expand partway, send the steam back to the steam
% generator, heat to Trh, finish the expansion from a drier start.
%
% Reheat needs a temperature and a pressure and we have neither yet. Temp is
% Tmax reused, since the reheater sits in the same steam generator and is built
% from the same materials, so it inherits the Stage 1 limit (Stage 5 checks that
% instead of asserting it). Pressure we do not commit to yet - sweep the whole
% Psg range at THREE reheat fractions at once, so nothing here rests on a number
% we have not justified. Stage 7 picks it.
%
% Then re-run the Stage 2 sweep with reheat on, same axes as the dry one.

cfgD = cycleConfig();               % one source of truth for Tmax and xmin
fracs = [0.15 0.22 0.30];           % Prh as a fraction of Psg
PsgSweep2 = 4000:500:22000;         % wider than Stage 2 - reheat unlocks it
etaP2 = nan(numel(fracs), numel(PsgSweep2)); % one row per reheat fraction
xP2   = nan(numel(fracs), numel(PsgSweep2));

for m = 1:numel(fracs)
    for n = 1:numel(PsgSweep2)
        r = cycleSolve(cycleConfig('Psg',PsgSweep2(n), ...
            'Prh',fracs(m)*PsgSweep2(n), 'Tmax',cfgD.Tmax, ...
            'Trh',cfgD.Tmax, 'Pext',[]));
        if r.ok, etaP2(m,n) = r.eta; xP2(m,n) = r.x_exit; end
    end
end

% One line per fraction on both axes, so it is obvious the conclusion does not
% depend on which one we picked. Legend below the axes - seven entries will not
% fit inside.
figure('Name','stage 4 - reheat vs no reheat');
lbl = arrayfun(@(f) sprintf('P_{rh} = %.2fP_{sg}', f), fracs, 'uni',0);

% Curves sit close together, so separate them by marker not color - yyaxis
% forces one color per side and all three end up looking identical.
mk = {'o','s','^'};

yyaxis left
plot(PsgSweep, 100*etaP, ':', 'LineWidth',2.0, ...
    'DisplayName','\eta, no reheat'); hold on;
for m = 1:numel(fracs)
    plot(PsgSweep2, 100*etaP2(m,:), '-', 'LineWidth',1.4, ...
        'Marker',mk{m}, 'MarkerSize',5, 'MarkerIndices',1:4:numel(PsgSweep2), ...
        'MarkerFaceColor','none', 'DisplayName',['\eta, ' lbl{m}]);
end
ylabel('\eta_{th} [%]');

yyaxis right
plot(PsgSweep, xP, ':', 'LineWidth',2.0, ...
    'DisplayName','x, no reheat'); hold on;
for m = 1:numel(fracs)
    plot(PsgSweep2, xP2(m,:), '-', 'LineWidth',1.4, ...
        'Marker',mk{m}, 'MarkerSize',5, 'MarkerIndices',3:4:numel(PsgSweep2), ...
        'MarkerFaceColor','none', 'DisplayName',['x, ' lbl{m}]);
end
yline(cfgD.xmin, '--', 'LineWidth',2.2, 'Color',[0.2 0.2 0.2], ...
    'DisplayName',sprintf('quality floor x = %.2f', cfgD.xmin));
ylabel('x_{exit}');

xlabel('P_{sg} [kPa]'); grid on;
legend('Location','southoutside','NumColumns',2, 'FontSize',8);
% Two lines - on one line this title is wider than the figure and gets clipped
title({'Efficiency and Exhaust Quality vs Steam Generator Pressure', ...
       'With and Without Reheat'});

fprintf('\nSTAGE 4 - steam gen pressure sweep, no reheat vs reheated\n');
fprintf('  reheat pressures tried: Prh = %s x Psg\n', mat2str(fracs));
fprintf('  %7s %8s %7s', 'Psg', 'eta dry', 'x dry');
for m = 1:numel(fracs)
    fprintf('  %6s%.2f %5s%.2f', 'eta ', fracs(m), 'x ', fracs(m));
end
fprintf('\n');
for psg = [8000 12000 16000 20000 22000]
    i1 = find(PsgSweep == psg);  i2 = find(PsgSweep2 == psg);
    fprintf('  %7d %8.4f %7.4f', psg, etaP(i1), xP(i1));
    for m = 1:numel(fracs)
        fprintf('  %10.4f %9.4f', etaP2(m,i2), xP2(m,i2));
    end
    fprintf('\n');
end
fprintf('  worst quality anywhere in the reheated sweep = %.4f (floor %.2f)\n', ...
    min(xP2(:)), cfgD.xmin);

% Two results.
%
% 1. Reheat is a quality lever far more than an efficiency lever. It lifts x
%   clear of the floor at EVERY Psg, not just one convenient point, and the
%   efficiency gain is a bonus.
%
% 2. The Stage 3 moisture ceiling is gone. Efficiency still climbing at the top
%   of the sweep, quality never near the floor for any fraction. So moisture no
%   longer tells us where to stop and we need whatever does.
%
% That turns out to be the critical point - no dome above it, so it stops being
% subcritical Rankine. And the dome collapses well before we get there:

fprintf('\n  vapor dome width at the steam generator pressure\n');
fprintf('  critical pressure, read from the steam tables = %.0f kPa\n', P.Pcrit);
fprintf('  %7s %8s %10s %10s\n','Psg','Tsat','hfg','sfg');
for psg = [8000 16000 20000 22000]
    fprintf('  %7d %8.1f %10.1f %10.4f\n', ...
        psg, P.Tsat(psg), P.hg(psg)-P.hf(psg), P.sg(psg)-P.sf(psg));
end

% The cycle also has to be drawable - the assignment wants all three diagrams
% showing the dome crossing. 931 kJ/kg of latent heat at 16 MPa draws cleanly,
% 142 at 22 MPa, 38 at 22.06. By then it is unreadable on a printed plot.
%
% So we need a rule for how narrow a crossing we will still draw. Written in
% entropy since T-s is the tightest of the three, and after a few test plots we
% settled on cfg.sfgMin = 1.0 kJ/kg-K. A judgment about a figure, nothing more,
% which is why it is one named number in the config.

pscan = 12000:25:22000;
sfgscan = arrayfun(@(p) P.sg(p) - P.sf(p), pscan);  % dome width vs pressure
Psg_max = pscan(find(sfgscan >= cfgD.sfgMin, 1, 'last'));  % highest legal Psg
fprintf('  sfg >= %.2f kJ/kg-K puts the ceiling at %.0f kPa (%.0f%% of critical)\n', ...
    cfgD.sfgMin, Psg_max, 100*Psg_max/P.Pcrit);

iCeil = find(PsgSweep2 == round(Psg_max/500)*500);   % nearest swept point
iOurs = find(PsgSweep2 == cfgD.Psg);
fprintf('  building at %.0f kPa instead of that ceiling costs %.4f eta\n', ...
    cfgD.Psg, etaP2(2,iCeil) - etaP2(2,iOurs));

% As such, cfg.Psg = 16000 is a DELIVERABLE limit, and the one number we
% deliberately do NOT take to its best value. Dome width sets the ceiling and we
% build below it so the T-s crossing stays drawable. The line above prints
% exactly what that costs us.

%% ---- Stage 5: how hot should the reheat be? ---------------------------
% Trh is its own knob - the reheater is a separate heat exchanger, so in
% principle we could reheat to a different temperature than we superheat to.
% Stage 4 just assumed Trh = Tmax. Check it here instead of asserting.

Trhsweep = 300:25:800;
etaR = nan(size(Trhsweep));  xR = nan(size(Trhsweep));
for n = 1:numel(Trhsweep)
    r = cycleSolve(cycleConfig('Psg',16000,'Prh',3500,'Trh',Trhsweep(n),'Pext',[]));
    if r.ok, etaR(n) = r.eta; xR(n) = r.x_exit; end
end

figure('Name','stage 5 - reheat temperature');
yyaxis left;  plot(Trhsweep, 100*etaR, 'LineWidth',1.5); ylabel('\eta_{th} [%]');
yyaxis right; plot(Trhsweep, xR, '--'); ylabel('x_{exit}');
yline(cfgD.xmin, '--', 'LineWidth',2.2, 'Color',[0.2 0.2 0.2]);
xlabel('T_{rh} [degC]'); grid on;
title('Efficiency and Exhaust Quality vs Reheat Temperature');

fprintf('\nSTAGE 5 - reheat temperature sweep (Psg=16000, Prh=3500)\n');
fprintf('  %6s %8s %8s\n','Trh','eta','x_exit');
for T = [350 450 550 600 700]
    i = find(Trhsweep == T);
    fprintf('  %6d %8.4f %8.4f\n', T, etaR(i), xR(i));
end

% Over 350 -> 700 degC efficiency moves 0.399 -> 0.424, about 2.5 points, while
% quality moves 0.837 -> 0.993, about 16. Same story as Stage 4 - Trh is a
% QUALITY knob far more than an efficiency one.
%
% Cold reheat is worse than useless. Below about 460 degC the exhaust is back
% under the floor and we paid for a whole extra heat exchanger to fix nothing.
%
% No peak again, so the ceiling comes from materials. Same steam generator, same
% alloys, same limit.
%
% As such, cfg.Trh = 620 = cfg.Tmax. Not a coincidence and not an independent
% choice.

%% ---- Stage 6: the feedwater heaters - how many, and where -------------
% Regeneration attacks a different loss to reheat. Dragging cold feedwater up to
% saturation is the worst part of the steam generator's job, since that heat goes
% in at low temperature. Bleed steam off the turbine to preheat it instead and
% the average temperature of heat addition goes up.
%
% How many heaters and at what pressures, settled together - counts mean nothing
% without a placement rule.
%
% WHERE THEY CAN SIT
% The feedwater climbs Tcond -> Tsat(Psg) before it boils, so that is the range.
% Open heaters leave as saturated liquid, so all of them sit below that line. N
% heaters cut the climb into N+1 steps and the last is always the steam
% generator's - a heater at Tsat(Psg) would bleed steam that had passed through
% no turbine at all.
%
% Space them evenly in SATURATION TEMPERATURE, not pressure, since they exist to
% close a temperature gap and the saturation curve is steep enough that equal
% pressure steps come out wildly unequal in temperature. Converting back is easy
% - a saturated state has one degree of freedom.

Tc = 25;  Tb = P.Tsat(cfgD.Psg);     % bottom and top of the feedwater climb
Pc = P.Psat(Tc);

% Equal saturation-temperature spacing for N heaters, as descending kPa
eqTsat = @(N) fliplr(arrayfun(@(t) P.Psat(t), Tc + (1:N)*(Tb-Tc)/(N+1)));

fprintf('\nSTAGE 6 - feedwater heaters\n');
fprintf('  the climb: %.1f degC (condenser) -> %.1f degC (Tsat at Psg)\n', Tc, Tb);

Peven = Pc + (1:2)*(cfgD.Psg-Pc)/3;  % what even pressure spacing would give
fprintf('  even in PRESSURE:    [%6.0f %6.0f] kPa -> Tsat [%.1f %.1f] degC\n', ...
    fliplr(Peven), P.Tsat(Peven(2)), P.Tsat(Peven(1)));
fprintf('  even in TEMPERATURE: [%6.1f %6.1f] degC -> P    [%.0f %.0f] kPa\n', ...
    fliplr(Tc + (1:2)*(Tb-Tc)/3), eqTsat(2));

% HOW MANY HEATERS
% Each heater gives back less than the one before, and each is another vessel,
% pump and control loop. Compare counts, stop where it flattens. Reheat held at
% 22% of Psg here - middle of the band Stage 4 found safe on quality. A
% placeholder, not a decision; Stage 7 sweeps it properly once the heaters are
% in.

PrhProv = round(0.22*cfgD.Psg/100)*100; % provisional reheat pressure

nH = 0:4;
etaH = nan(size(nH));  xH = nan(size(nH));  stH = nan(size(nH));
etaTie = nan(size(nH)); stTie = nan(size(nH));

fprintf('\n  heater count, reheat held at %d kPa, heaters placed by the rule\n', ...
    PrhProv);
fprintf('  %-3s %-26s %8s %8s %7s %9s\n', ...
    'N','Pext (kPa)','eta','x_exit','states','d_eta');
for k = 1:numel(nH)
    Pe = eqTsat(nH(k));
    r  = cycleSolve(cycleConfig('Psg',cfgD.Psg,'Prh',PrhProv,'Pext',Pe));
    etaH(k)=r.eta; xH(k)=r.x_exit; stH(k)=height(r.states);
    fprintf('  %-3d %-26s %8.4f %8.4f %7d', nH(k), ...
        ['[' sprintf('%.0f ',Pe) ']'], etaH(k), xH(k), stH(k));
    if k > 1, fprintf(' %+9.4f', etaH(k)-etaH(k-1)); end
    fprintf('\n');

    % Same counts with the reheat sitting on the top extraction. Stage 4 flagged
    % that shared tap as worth having, and the state count it produces ends up
    % deciding this stage.
    if nH(k) >= 1
        rt = cycleSolve(cycleConfig('Psg',cfgD.Psg,'Prh',Pe(1),'Pext',Pe));
        if rt.ok, etaTie(k)=rt.eta; stTie(k)=height(rt.states); end
    end
end

fprintf('\n  with the reheat tied to the top extraction instead\n');
fprintf('  %-3s %8s %7s\n','N','eta','states');
for k = 2:numel(nH)
    fprintf('  %-3d %8.4f %7d\n', nH(k), etaTie(k), stTie(k));
end

figure('Name','stage 6 - heater count');
yyaxis left;  plot(nH, 100*etaH, '-o', 'LineWidth',1.5); ylabel('\eta_{th} [%]');
yyaxis right; plot(nH, stH, '-s'); hold on; plot(nH, stTie, '-^');
ylabel('distinct states');
yline(9, '--', 'LineWidth',2.2, 'Color',[0.2 0.2 0.2]);
xlabel('number of open feedwater heaters'); grid on;
legend('\eta','states (reheat separate)','states (shared tap)', ...
       'Location','southeast');
title('Efficiency and State Count vs Number of Feedwater Heaters');

% Gains: 3.4 points, then 1.4, then 1.2, then 0.5. Flattens, but not sharply, so
% we should not pretend two heaters matches three.
%
% State count is what decides it. One heater by our rule sits at 1153 kPa, and
% tying the reheat to it drags the reheat down there too - 8 states, which fails
% outright, with the reheat far below anything Stage 4 liked. Two heaters puts
% the top extraction at 3341 kPa and gives 11 states.
%
% As such, we choose two heaters. One is not legal with the shared tap, and
% three costs another vessel, pump and control loop for under a point. Three IS
% more efficient than what we built and we do not pretend otherwise.

% Check the rule against the model: pin the top heater, sweep the low one
pe2Sweep = 100:25:1500;
etaE = nan(size(pe2Sweep));
for n = 1:numel(pe2Sweep)
    r = cycleSolve(cycleConfig('Psg',cfgD.Psg,'Prh',PrhProv, ...
        'Pext',[PrhProv pe2Sweep(n)]));
    if r.ok, etaE(n) = r.eta; end
end
[bestE, iE] = max(etaE);            % best low-heater placement found
Pheur = eqTsat(2);                  % what the rule asks for

figure('Name','stage 6 - low heater placement');
plot(pe2Sweep, 100*etaE, 'LineWidth',1.5); hold on;
xline(Pheur(2), ':'); xline(300, '-');
xlabel('P_{ext,2} [kPa]'); ylabel('\eta_{th} [%]'); grid on;
legend('sweep','equal-T_{sat} rule','our choice','Location','southeast');
title('Efficiency vs Low Heater Extraction Pressure');

fprintf('\n  swept peak at Pe2 = %d kPa, eta = %.4f\n', pe2Sweep(iE), bestE);
fprintf('  rule says    %d kPa, eta = %.4f  (costs %.4f)\n', ...
    round(Pheur(2)), etaE(pe2Sweep==300), bestE - etaE(pe2Sweep==300));

% Rule says 291 kPa, sweep peaks at 250. Broad enough that the exact number
% barely matters, so the rule holds up.
%
% One caveat: the rule only knows the mixing loss inside the heaters, not the
% turbine work we give up by bleeding earlier. Those pull opposite ways, so the
% true optimum balances both while the rule only sees one side. Which is why we
% sweep to check it instead of trusting it.
%
% As such, Pext = [3500 300] kPa, the rule's [3341 291] rounded off. Costs a
% ten-thousandth of a point.

Pdesign = [3500 300];

%% ---- Stage 7: at what pressure should we reheat? ----------------------
% Prh is one of the few numbers here that IS a real interior optimum. Too high
% and the reheat happens before the steam needs it, too low and there is no
% expansion left, so the extra heat just leaves through the condenser.
%
% Swept twice: bare cycle from Stage 4, then with the Stage 6 heaters pinned.
% Both, because the answer depends on the heaters being there.

prhSweep = 750:250:8000;
etaRh = nan(size(prhSweep));  xRh = nan(size(prhSweep));
for n = 1:numel(prhSweep)
    r = cycleSolve(cycleConfig('Psg',cfgD.Psg,'Prh',prhSweep(n),'Pext',[]));
    if r.ok, etaRh(n) = r.eta; xRh(n) = r.x_exit; end
end
[bestNo, iNo] = max(etaRh);         % peak on the bare cycle

% Heaters pinned so Prh is the only thing moving. Prh and Pext(1) are the same
% number in the final design, so sweeping the config variable alone would move
% two things at once.
etaRh2 = nan(size(prhSweep));
for n = 1:numel(prhSweep)
    r = cycleSolve(cycleConfig('Psg',cfgD.Psg,'Prh',prhSweep(n), ...
        'Pext',Pdesign));
    if r.ok, etaRh2(n) = r.eta; end
end
[bestWith, iWith] = max(etaRh2);

figure('Name','stage 7 - reheat pressure');
plot(prhSweep, 100*etaRh,  'LineWidth',1.5); hold on;
plot(prhSweep, 100*etaRh2, 'LineWidth',1.5);
xline(3500, ':');
xlabel('P_{rh} [kPa]'); ylabel('\eta_{th} [%]'); grid on;
legend('no heaters','with 2 heaters fixed','Location','southeast');
title('Efficiency vs Reheat Pressure');

% How wide is the top of that peak? Anything within 0.0005 of the best is
% indistinguishable to us, so find the band, not a point.
flat = prhSweep(etaRh2 > bestWith - 0.0005);

fprintf('\nSTAGE 7 - reheat pressure\n');
fprintf('  no heaters:     peak at Prh = %5d kPa (%.0f%% of Psg), eta = %.4f\n', ...
    prhSweep(iNo), 100*prhSweep(iNo)/cfgD.Psg, bestNo);
fprintf('  with 2 heaters: peak at Prh = %5d kPa (%.0f%% of Psg), eta = %.4f\n', ...
    prhSweep(iWith), 100*prhSweep(iWith)/cfgD.Psg, bestWith);
fprintf('  within 0.0005 of that peak: Prh = %d to %d kPa\n', ...
    min(flat), max(flat));
fprintf('  our choice %d kPa sits inside that band: %d\n', ...
    Pdesign(1), Pdesign(1) >= min(flat) && Pdesign(1) <= max(flat));

% Three results.
%
% 1. The optimum MOVES once the heaters are in, 1750 -> 2750 kPa. Regeneration
%   is already covering the low temperature end, which frees the reheat to sit
%   higher. Sweeping on the bare cycle and never revisiting would have left us
%   at the wrong number - which is why this stage runs after Stage 6 and not
%   before.
%
% 2. The peak is very flat. Not worth agonizing over, and not a number to claim
%   to four figures.
%
% 3. That flatness buys freedom. Put Prh right on the high extraction and the HP
%   exhaust does double duty as reheater inlet and bleed, so one tap on the
%   casing instead of two and one fewer state to draw.
%
% As such, cfg.Prh = 3500 kPa, tied to Pext(1). The check above confirms it
% lands inside the flat band, so the shared tap costs essentially nothing.

%% ---- Stage 8: the ordering - where does reheat sit? ------------------
% Numbers are fixed. Now the ARRANGEMENT: given one reheat and two bleeds, what
% order do they come in down the expansion?
%
% We never tell cycleSolve the topology, it works it out from where Prh falls
% relative to Pext. So every row below is the same solver on a different
% pressure vector, nothing else changing.

V = {};
V{end+1} = struct('name','reheat = high extraction (shared tap)', ...
                  'cfg', {{'Pext',[3500 300],'Prh',3500}});
V{end+1} = struct('name','two HP sections before reheat', ...
                  'cfg', {{'Pext',[6000 300],'Prh',3500}});
V{end+1} = struct('name','both heaters fed from LP side', ...
                  'cfg', {{'Pext',[1200 300],'Prh',3500}});
V{end+1} = struct('name','both heaters fed from HP side', ...
                  'cfg', {{'Pext',[8000 5000],'Prh',3500}});
V{end+1} = struct('name','no reheat, two heaters', ...
                  'cfg', {{'Pext',[3500 300],'Prh',[]}});
V{end+1} = struct('name','three heaters, one reheat', ...
                  'cfg', {{'Pext',[5230 1153 123],'Prh',5230}});

fprintf('\nSTAGE 8 - architecture variants\n');
fprintf('%-38s %7s %-16s %8s %8s %8s %7s\n', ...
    'variant','Prh','Pext','eta','x_exit','w_net','states');

% Run through each configuration
for k = 1:numel(V)
    % Generate cycle from struct
    c = cycleConfig(V{k}.cfg{:});
    % Solve cycle
    r = cycleSolve(c);

    % Print the pressures too, otherwise the table says which arrangement won
    % without saying what it actually was
    if isempty(c.Prh), rhStr = 'none'; else, rhStr = sprintf('%d', c.Prh); end
    exStr = ['[' strtrim(sprintf('%d ', c.Pext)) ']'];

    % Print if it solves. State count matters here too, floor of 9.
    if r.ok
        fprintf('%-38s %7s %-16s %8.4f %8.4f %8.1f %7d\n', ...
            V{k}.name, rhStr, exStr, r.eta, r.x_exit, r.wNet, height(r.states));
    else
        fprintf('%-38s %7s %-16s  INVALID: %s\n', ...
            V{k}.name, rhStr, exStr, r.msg);
    end
end

% Both heaters off the HP side is clearly the worst. Those bleeds are hot,
% barely-used steam thrown at feedwater that is already nearly saturated.
% Extraction wants to be TEMPERATURE-MATCHED to the water it heats, same
% argument as the Stage 6 placement rule.
%
% Everything else lands within a quarter of a point. Another flat direction,
% like the reheat pressure.
%
% The shared tap wins, but narrowly, and it wins on hardware not efficiency: one
% fewer tap on the casing and one fewer state to draw.
%
% As such, we keep the shared tap. Small margin, and we do not overclaim it.

%% ---- Stage 9: the whole progression in one table ---------------------
% Every stage in one place. Read top to bottom it is the whole argument, since
% each row fixes something the row above it got wrong.

why = {'starting point - drawn on day one'
       'superheat to the materials ceiling'
       'raise Psg - but the exhaust goes wet'
       'reheat, placed badly, to recover quality'
       'reheat moved into its flat band'
       'one heater, placed by the rule'
       'two heaters - the design we land on'};

% Tmax from the config, not typed seven times, so the progression cannot drift
% away from the design it is supposed to end on
Tm = cfgD.Tmax;
cfgs = { cycleConfig('Psg',8000, 'Tmax',P.Tsat(8000)+0.1,'Pext',[],'Prh',[])
         cycleConfig('Psg',8000, 'Tmax',Tm,'Pext',[],'Prh',[])
         cycleConfig('Psg',cfgD.Psg,'Tmax',Tm,'Pext',[],'Prh',[])
         cycleConfig('Psg',cfgD.Psg,'Tmax',Tm,'Pext',[],'Prh',8000)
         cycleConfig('Psg',cfgD.Psg,'Tmax',Tm,'Pext',[],'Prh',3500)
         cycleConfig('Psg',cfgD.Psg,'Tmax',Tm,'Pext',eqTsat(1),'Prh',3500)
         cycleConfig('Psg',cfgD.Psg,'Tmax',Tm,'Pext',Pdesign,'Prh',Pdesign(1)) };

eta = nan(numel(cfgs),1); xex = eta; nst = eta; mdo = eta;
for k = 1:numel(cfgs)
    r = cycleSolve(cfgs{k});
    eta(k)=r.eta; xex(k)=r.x_exit; nst(k)=height(r.states); mdo(k)=r.mdot;
end

storyTable = table((0:numel(cfgs)-1)', why, eta, xex, nst, mdo, ...
    'VariableNames', {'stage','change','eta','x_exit','states','mdot_kg_s'});
fprintf('\nDESIGN PROGRESSION\n');
disp(storyTable);
writetable(storyTable, 'designIteration.csv');

% Sanity check: every row still makes 150 MW (the mass flow column takes care of
% that), and the last row has to clear 9 states and 0.90 quality.
fprintf('THE DESIGN WE HAND ON\n');
fprintf('  Psg = %d kPa | Prh = %d kPa | Pext = [%d %d] kPa\n', ...
    cfgD.Psg, Pdesign(1), Pdesign);
fprintf('  Tmax = Trh = %g degC | 2 open FWH | eta = %.4f\n', ...
    cfgD.Tmax, eta(end));
fprintf('  states %d (need 9) | x_exit %.4f (need %.2f) | mdot %.1f kg/s\n', ...
    nst(end), xex(end), cfgD.xmin, mdo(end));

% Answers what Stage 3 left open. The exhaust lands at 0.952 against a floor of
% 0.90, so the constraint is slack by 0.05 and any floor from 0.88 to 0.92 gives
% the same design. The number we were least sure about did not drive anything.
%
% Also worth noticing: mass flow goes UP as the cycle gets more efficient, 90 ->
% 108 kg/s. Regeneration buys efficiency by making some of the steam do less
% work, so we need more total flow for the same 150 MW. Better cycle, physically
% bigger machine.
%
% These go into cycleConfig.m as the defaults. runStudy.m takes it from there.

%% ---- Every design variable in one place --------------------------------
% Every value the cycle depends on in one place, read from the config so it
% cannot drift out of date.

cfgF = cycleConfig();
RF   = cycleSolve(cfgF);

varName = { 'Steam generator pressure, Psg'
            'Reheat pressure, Prh'
            'Extraction pressure 1, Pext(1)'
            'Extraction pressure 2, Pext(2)'
            'Condenser pressure, Pcond'
            'Superheater exit temp, Tmax'
            'Reheater exit temp, Trh'
            'Condenser temp, Tcond'
            'Cold reservoir, TL'
            'Hot reservoir, TH'
            'Turbine isentropic efficiency, eta_t'
            'Pump isentropic efficiency, eta_p'
            'Exhaust quality floor, xmin'
            'Dome width floor, sfgMin'
            'Critical pressure, Pcrit'
            'Required net power, Wnet' };

varVal  = [ cfgF.Psg; cfgF.Prh; cfgF.Pext(1); cfgF.Pext(2); cfgF.Pcond
            cfgF.Tmax; cfgF.Trh; cfgF.Tcond; cfgF.TL_C; cfgF.TH_C
            cfgF.eta_t; cfgF.eta_p; cfgF.xmin; cfgF.sfgMin
            cfgF.Pcrit; cfgF.Wnet ];

varUnit = { 'kPa';'kPa';'kPa';'kPa';'kPa';'degC';'degC';'degC';'degC';'degC'
            '-';'-';'-';'kJ/kg-K';'kPa';'kW' };

varTable = table(varName, varVal, varUnit, ...
    'VariableNames', {'variable','value','unit'});
fprintf('\nDESIGN VARIABLES\n');
disp(varTable);
writetable(varTable, 'designVariables.csv');

%% ---- Export the Appendix B figures --------------------------------------
% Each stage figure saved under its Appendix B number so the filenames match the
% references. Painters keeps them as vectors.

figMap = { 'stage 1 - superheat',               'fig_B1_superheat'
           'stage 2 - steam generator pressure','fig_B2_steamGenPressure'
           'stage 4 - reheat vs no reheat',     'fig_B3_reheatComparison'
           'stage 5 - reheat temperature',      'fig_B4_reheatTemperature'
           'stage 6 - heater count',            'fig_B5_heaterCount'
           'stage 6 - low heater placement',    'fig_B6_lowHeaterPlacement'
           'stage 7 - reheat pressure',         'fig_B7_reheatPressure' };

for k = 1:size(figMap,1)
    fh = findobj('Type','figure','Name',figMap{k,1});
    if isempty(fh), continue, end       % section not run this session
    set(fh(1), 'Renderer', 'painters');
    exportgraphics(fh(1), [figMap{k,2} '.png'], 'Resolution', 300);
end
fprintf('\nexported %d Appendix B figures\n', size(figMap,1));
