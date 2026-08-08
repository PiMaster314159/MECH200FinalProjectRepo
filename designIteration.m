%% MECH 200 final project - how we got to the final design
% Every number established in cycleConfig.m came from iteration using this 
% script. Each stage in this script starts from the cycle we had at the 
% end of the last stage and changes exactly ONE thing.
%
% Ultimately, through this iteration, we found that almost none of the
% values we control were optima. The cycle wants more pressure and more
% temperature essentially forever, so nearly every number in the config is
% a LIMIT we imposed rather than a peak we climbed to. We identify each
% limit and justify its value here and in our report. The exceptions are
% the reheat and extraction pressures, which DO have interior optima, and
% which are covered in Stages 7 and 6 respectively.
%
% In this document we build the architecture and choose rough but
% defensible numbers for each variable, using coarse sweeps and standard
% design rules. We are looking for the SHAPE of the cycle: how each
% variable affects it, which limit stops it, and what the arrangement
% should be.
%
% We are NOT fine-tuning. Nothing in this file is claimed to be optimal to
% the fourth decimal, and no formal optimization happens here. The design
% that comes out of this document is a starting point, and runStudy.m is
% where it gets swept properly and handed to a constrained optimizer.
%
% Run sections individually (ctrl+enter). Requires XSteam.m on the path.
clear; clc;

%% ---- Stage 0: simple Rankine cycle -------------------------------------
% We build a textbook Rankine with four components: pump, steam generator, turbine, 
% condenser. No superheat, no reheat, and no feedwater heating. Saturated 
% vapor enters the turbine. Steam generator pressure picked as a round starting 
% number, nothing more.
%
% By starting here, we create a cycle that we could draw immediately, and
% every later step exists to improve its efficiency/fix something wrong with 
% it.

P  = steamProps();

% Kept just under 10 MPa on purpose. XSteam only defines its
% high-temperature region (800-2000 degC) BELOW 10 MPa, so at exactly
% 10000 kPa the Stage 1 sweep dies at 800 degC and cannot reach the
% reservoir temperature at all.
Psg0 = 9000;

% Turbine inlet is dry saturated vapor. We nudged it just past Tsat because
% we found that XSteam's h_pT is ambiguous exactly on the saturation line - 
% at Tsat it cannot tell which side of the dome we mean, and hands back NaN.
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

% Two problems with this cycle jump out immediately. First, the state count
% does not meet the project requirement. Second, the 28% moisture is a
% physical problem with the system: the textbook states that it is common
% practice to maintain 90% quality at turbine exit, so we must adjust our
% cycle accordingly (done in Stage 3).

%% ---- Stage 1: add superheat, then look for a reason to stop ------------
% Superheating raises the average temperature we add heat at, so it should
% raise efficiency. The question is not whether to superheat - it is how
% much, and nothing so far tells us where to stop, other than the
% reservoir temperature of 1950 degC.
%
% As such, we sweep Tmax and look for a peak.

% Start clear of Tsat(Psg0) rather than at a fixed 300 degC. Below the
% saturation line h_pT hands back compressed LIQUID, and expanding that
% through a turbine produces a meaningless first point and a kink where the
% sweep crosses into steam. Rounded up to a multiple of 50 so the readouts
% below still land on exact sweep values.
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

% Through this sweep, we found that there is no peak. Efficiency climbs the
% whole way to the reservoir temperature and would keep climbing if the 
% reservoir were hotter. The first and second laws are satisfied perfectly 
% with a 1900 degC turbine inlet.
%
% As such, if the model has no interior optimum then our limit CANNOT come
% from thermodynamics. For turbine inlet temperature we therefore impose a
% materials limit. According to Fundamentals of Engineering Thermodynamics
% by Moran and Shapiro, the highest steam temperature allowed at the
% turbine inlet is about 620 degC.
%
% -> cfg.Tmax = 620 is a MATERIALS limit, which we cite in the assumptions
% list. It is not a thermodynamic result and we should not present it as
% one.

%% ---- Stage 2: raise steam generator pressure, and watch the exhaust ----
% Same logic, next variable. Raising Psg raises Tsat, which raises the
% average temperature of heat addition, so efficiency should improve again.

% Tmax and the quality floor are read from the config rather than typed in
% here, so this sweep and the reheated one in Stage 4 are guaranteed to be
% run at the same temperature - otherwise the two curves get plotted on the
% same axes without being comparable.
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

% Efficiency still climbs, but this time something else moves with it. The
% exhaust gets wetter the whole way: 0.98 at 2 MPa down to 0.84 at 22 MPa.
% We did not put that tradeoff in - it falls out of the shape of the dome.
% Higher Psg means the expansion starts further left on the T-s diagram, so
% it lands deeper inside the dome.
%
% This is the point in the project where the moisture question became
% unavoidable, and we had to go find out whether it mattered.

%% ---- Stage 3: Exploring exhaust quality --------------------------------
% Nothing in the first or second law forbids a wet exhaust - Stage 0 ran at
% x = 0.72 and every conservation check in cycleSolve passed. The limit is
% mechanical rather than thermodynamic, since wet steam erodes the last
% stage of turbine blades.
%
% The textbook gives 0.9 as the widely accepted lower limit on exhaust
% quality, so we take that as our floor. This is an ASSUMPTION imposed from
% outside rather than something our model produced, so it needs a citation.
% Stage 9 comes back to check how much the finished design leans on it.

fprintf('\nSTAGE 3 - where the no-reheat cycle runs out of room\n');
iBad = find(xP < cfgD.xmin, 1);     % first sweep point under the floor
fprintf('  x_exit drops below %.2f at Psg = %.0f kPa\n', ...
    cfgD.xmin, PsgSweep(iBad));
fprintf('  so without reheat we cannot get past about %.1f MPa.\n', ...
    PsgSweep(iBad)/1000);

%% ---- Stage 4: reheat, and how far it lets the steam gen pressure go ------
% Stage 2 currently has us stuck: we want high Psg for efficiency, but high 
% Psg soaks the exhaust. We use reheat to improve our system; by expanding 
% partway, take the steam back out to the steam generator, heat it to Trh again, and 
% finish the expansion from a much drier starting point.
%
% Reheat needs a temperature and a pressure, and we do not know either yet.
% For the temperature we reuse Tmax, since the reheater sits in the same
% steam generator as the superheater and is built from the same materials, so it
% inherits the Stage 1 limit. Stage 5 checks that rather than asserting it.
%
% For the pressure we refuse to commit yet. Instead of picking one Prh we
% sweep the whole steam generator pressure range at SEVERAL reheat fractions at
% once, so nothing we conclude here depends on a number we have not
% justified. Stage 7 picks the actual value.
%
% We then re-run the Stage 2 sweep with reheat on and plot it on the same
% axes as the dry one, so the improvement shows across the whole pressure
% range rather than at one point we chose in advance.

cfgD = cycleConfig();               % one source of truth for Tmax and xmin
fracs = [0.15 0.22 0.30];           % Prh as a fraction of Psg
PsgSweep2 = 4000:500:22000;          % wider than Stage 2 - reheat unlocks it
etaP2 = nan(numel(fracs), numel(PsgSweep2));  % one row per reheat fraction
xP2   = nan(numel(fracs), numel(PsgSweep2));

for m = 1:numel(fracs)
    for n = 1:numel(PsgSweep2)
        r = cycleSolve(cycleConfig('Psg',PsgSweep2(n), ...
            'Prh',fracs(m)*PsgSweep2(n), 'Tmax',cfgD.Tmax, ...
            'Trh',cfgD.Tmax, 'Pext',[]));
        if r.ok, etaP2(m,n) = r.eta; xP2(m,n) = r.x_exit; end
    end
end

% One line per reheat fraction on both axes, so it is obvious the
% conclusion does not depend on which fraction we picked. Legend goes below
% the axes because seven entries will not fit inside them.
figure('Name','stage 4 - reheat vs no reheat');
lbl = arrayfun(@(f) sprintf('P_{rh} = %.2fP_{sg}', f), fracs, 'uni',0);

% The three reheat curves sit close together, so we separate them by marker
% rather than by color - yyaxis forces one color per side, which otherwise
% makes all three lines on an axis look identical.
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

% Two results come out of this.
%
% First, reheat helps quality far more than efficiency. It lifts x clear of
% the floor at EVERY steam generator pressure, not just at one convenient point, and
% the efficiency gain is a bonus. This is why reheat is usually presented
% as a fix for the moisture problem rather than the efficiency problem.
%
% Second, the moisture ceiling from Stage 3 is gone. Efficiency is still
% climbing at the top of the sweep and quality never approaches the floor
% for any of the three fractions, so moisture no longer tells us where to
% stop and we have to find whatever does.
%
% That turns out to be the critical point. Above it there is no boiling and
% no vapor dome to cross, so the cycle stops being subcritical Rankine at
% all - and the dome collapses well before we reach it:

fprintf('\n  vapor dome width at the steam generator pressure\n');
fprintf('  critical pressure, read from the steam tables = %.0f kPa\n', P.Pcrit);
fprintf('  %7s %8s %10s %10s\n','Psg','Tsat','hfg','sfg');
for psg = [8000 16000 20000 22000]
    fprintf('  %7d %8.1f %10.1f %10.4f\n', ...
        psg, P.Tsat(psg), P.hg(psg)-P.hf(psg), P.sg(psg)-P.sf(psg));
end

% As well as being efficient, our cycle has to be clearly drawable, since
% the assignment requires P-v, T-v and T-s diagrams showing the process
% crossing the vapor dome. At 16 MPa the steam generator crosses 931 kJ/kg of latent
% heat, which draws cleanly. At 22 MPa it is 142 kJ/kg, and at 22.06 MPa
% only 38, by which point the crossing is too narrow to read on a printed
% plot.
%
% So we need a rule for how narrow a crossing we will still draw. We write
% it in entropy, since the T-s diagram is the tightest of the three, and
% after several test plots we settled on the two-phase region spanning at
% least cfg.sfgMin = 1.0 kJ/kg-K. That is a judgment about a figure and
% nothing more, which is why it lives in the config as one named number
% instead of being buried inside a pressure.

pscan = 12000:25:22000;
sfgscan = arrayfun(@(p) P.sg(p) - P.sf(p), pscan);  % dome width vs pressure
Psg_max = pscan(find(sfgscan >= cfgD.sfgMin, 1, 'last'));  % highest legal Psg
fprintf('  sfg >= %.2f kJ/kg-K puts the ceiling at %.0f kPa (%.0f%% of critical)\n', ...
    cfgD.sfgMin, Psg_max, 100*Psg_max/P.Pcrit);

iCeil = find(PsgSweep2 == round(Psg_max/500)*500);   % nearest swept point
iOurs = find(PsgSweep2 == cfgD.Psg);
fprintf('  building at %.0f kPa instead of that ceiling costs %.4f eta\n', ...
    cfgD.Psg, etaP2(2,iCeil) - etaP2(2,iOurs));

% -> cfg.Psg = 16000 is a DELIVERABLE limit rather than a thermodynamic
%    one, and it is the one number in this design we are deliberately NOT
%    taking to its best value. The dome width rule above sets the hard
%    ceiling and we build below it, so the T-s crossing stays comfortably
%    drawable. The line above prints exactly what that margin costs us.

%% ---- Stage 5: how hot should the reheat be? ---------------------------
% Trh is a separate knob from Tmax, since the reheater is its own heat
% exchanger and in principle we could reheat to a different temperature
% than we superheat to. We sweep it and see which way it pushes.
%
% Stage 4 assumed Trh = Tmax and leaned on the materials argument to
% justify it. This is where we check that assumption instead of leaving it
% asserted.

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

% Looking at the two columns side by side, over 350 -> 700 degC the
% efficiency moves 0.399 -> 0.424, about 2.5 points, while the quality
% moves 0.837 -> 0.993, about 16 points. Much like the reheat fraction,
% Trh is a QUALITY knob far more than an efficiency knob, which is the same
% conclusion Stage 4 reached about reheat in general.
%
% We also see that a cold reheat is worse than useless for us: below about
% Trh = 460 degC the exhaust is back under the 0.90 floor, so we have paid
% for a whole extra heat exchanger to fix nothing.
%
% This is the same story as Stage 1 - there is no peak, so the ceiling has
% to come from materials. The reheater sits in the same steam generator as
% the superheater and is built from the same alloys, so it should inherit
% the same limit.
%
% -> cfg.Trh = 620 = cfg.Tmax, for the same reason. This is not a
%    coincidence, and it is not an independent choice.

%% ---- Stage 6: the feedwater heaters - how many, and where -------------
% We now turn to regeneration, which attacks a different loss to reheat.
% The most taxing part of the steam generator's job is dragging cold feedwater past 
% saturation, because that heat goes in at low temperature. Bleeding steam
% out of the turbine to preheat the feedwater moves that duty out of the
% steam generator and into a mixing chamber, which raises the average temperature at
% which we add heat and so raises the efficiency of our cycle.
%
% We settle two questions together here, since neither makes sense alone:
% how many heaters we use, and what pressure each one bleeds at. We cannot
% compare counts fairly without first setting a placement rule, otherwise
% we are only comparing how well we guessed the pressures.
%
% WHERE THE HEATERS CAN SIT
% The feedwater climbs from Tcond up to Tsat(Psg) before it starts boiling,
% and that is the top of our range. Past that point the heat goes into
% boiling at constant temperature, which is the steam generator's job. An
% open heater leaves as a saturated liquid by design, so every heater has
% to sit below that line.
%
% N heaters cut the climb into N+1 steps, and the last step always belongs
% to the steam generator. A heater sitting at Tsat(Psg) would have to bleed
% steam at the steam generator pressure, which has passed through no
% turbine and therefore saves us nothing.
%
% We space the heaters evenly in SATURATION TEMPERATURE rather than evenly
% in pressure, since the heaters exist to close a temperature gap. The
% saturation curve is steep enough that equal pressure steps come out
% wildly unequal in temperature. Converting back is easy, as a saturated
% state has one degree of freedom, so fixing T fixes P.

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
% Each heater we add gives back less than the one before, and each one is
% another vessel, pump and control loop, so we compare counts and stop
% where the efficiency curve flattens. We hold the reheat at 22% of Psg for
% this comparison, which is the middle of the band Stage 4 showed to be
% safe on quality. This is a placeholder rather than a decision, and
% Stage 7 sweeps Prh properly once the heaters are in place.

PrhProv = round(0.22*cfgD.Psg/100)*100;   % provisional reheat pressure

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

    % Same counts, but with the reheat sitting on the top extraction. Stage
    % 4 flagged that shared tap as something worth having, and the state
    % count it produces turns out to decide this stage.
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

% The first heater is worth about 3.4 points, the second 1.4, the third 1.2
% and the fourth 0.5. The curve flattens, but not sharply, so we should not
% pretend a two-heater cycle matches a three-heater one.
%
% What ultimately decides it for us is the state count. A single heater
% placed by our rule sits at 1153 kPa, and tying the reheat to it drags the
% reheat down there as well. This collapses the cycle to 8 states, which
% fails the assignment outright, and it also puts the reheat far below
% anything Stage 4 found sensible. Two heaters puts the top extraction at
% 3341 kPa and gives 11 states, clearing our required state count with
% margin to spare.
%
% -> we choose two heaters. One is not a legal design in the shared tap
%    arrangement, and three costs a third vessel, pump and control loop for
%    under a point of efficiency. Three IS more efficient than what we
%    built, and there is no reason to pretend otherwise.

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

% Our rule asks for 291 kPa and the sweep peaks at 250, which is about a
% third of a percent apart in efficiency. The peak is broad enough that the
% exact number barely matters, so the rule is doing a good job here.
%
% One caveat is worth stating. The rule only accounts for the mixing loss
% inside the heaters, and says nothing about the turbine work we give up by
% bleeding the steam earlier. These two effects pull in opposite
% directions, so the true optimum balances both while the rule only knows
% one side of it. This is exactly why we sweep to check the rule rather
% than trusting it outright.
%
% -> Pext = [3500 300] kPa, which is our rule's [3341 291] rounded to
%    reasonable numbers, and it still leaves room for our optimizer. The
%    rounding costs us a ten-thousandth of a point.

Pdesign = [3500 300];

%% ---- Stage 7: at what pressure should we reheat? ----------------------
% We found that Prh is one of the few numbers here that IS a genuine
% interior optimum. Too high and the reheat happens before the steam has
% expanded enough to need it. Too low and the reheated steam has almost
% no expansion left to do, so the extra heat mostly leaves through the
% condenser.
%
% We sweep it twice: once on the bare cycle from Stage 4, and once with the
% two heaters from Stage 6 pinned in place. Running both is what shows the
% answer depends on the heaters being there.

prhSweep = 750:250:8000;
etaRh = nan(size(prhSweep));  xRh = nan(size(prhSweep));
for n = 1:numel(prhSweep)
    r = cycleSolve(cycleConfig('Psg',cfgD.Psg,'Prh',prhSweep(n),'Pext',[]));
    if r.ok, etaRh(n) = r.eta; xRh(n) = r.x_exit; end
end
[bestNo, iNo] = max(etaRh);         % peak on the bare cycle

% Same sweep with the heaters pinned, so Prh is the only thing moving. In
% the final design Prh and Pext(1) are the same number, so sweeping the
% config variable alone would move two things at once.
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
% indistinguishable for our purposes, so find the band rather than a point.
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

% We get three results out of this sweep.
%
% 1. The optimum MOVES once the heaters are in place, from about 1750 kPa
%    to about 2750 kPa. This is because regeneration is already handling
%    the low temperature end of the heat addition, which frees the reheat
%    to sit higher. Sweeping Prh on the bare cycle and never revisiting it
%    would have left us at the wrong number, which is why we run this stage
%    after Stage 6 rather than before it.
%
% 2. The peak is very flat, so this is not a number worth agonizing over,
%    and we should not claim it to four figures.
%
% 3. Because it is that flat, we can spend the freedom elsewhere. Putting
%    Prh exactly on the high extraction pressure makes the HP turbine
%    exhaust do double duty as both the reheater inlet and the bleed to the
%    high heater, so we only need one tap on the turbine casing instead of
%    two, and the cycle picks up one fewer distinct state.
%
% -> cfg.Prh = 3500 kPa, tied to Pext(1). The check above confirms that it
%    lands inside the flat band, so the shared tap costs us essentially
%    nothing.

%% ---- Stage 8: the ordering - where does reheat sit? ------------------
% Everything above fixed the numbers. Here we check the ARRANGEMENT, which
% is a separate question: given one reheat and two bleeds, in what order do
% they happen down the expansion?
%
% We never tell cycleSolve the topology - it infers it from where Prh falls
% relative to the extraction pressures. Every arrangement below is
% therefore the same solver run on a different pressure vector, which makes
% this as clean a comparison as we can get, since nothing else changes.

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

    % Print the pressures alongside the results, otherwise the table says
    % which arrangement won without saying what the arrangement actually was
    if isempty(c.Prh), rhStr = 'none'; else, rhStr = sprintf('%d', c.Prh); end
    exStr = ['[' strtrim(sprintf('%d ', c.Pext)) ']'];

    % If cycle is solvable, print important info. The state count matters
    % here too - the assignment sets a floor of 9.
    if r.ok
        fprintf('%-38s %7s %-16s %8.4f %8.4f %8.1f %7d\n', ...
            V{k}.name, rhStr, exStr, r.eta, r.x_exit, r.wNet, height(r.states));
    else
        fprintf('%-38s %7s %-16s  INVALID: %s\n', ...
            V{k}.name, rhStr, exStr, r.msg);
    end
end

% The ordering tells us three things.
%
% Bleeding both heaters from the HP side is clearly the worst arrangement.
% Those bleeds are hot, high-quality steam that we have barely used, and we
% are throwing it at feedwater that is already nearly saturated. The
% extraction wants to be TEMPERATURE-MATCHED to the water it heats, which
% is the same argument that produced our placement rule in Stage 6.
%
% Splitting the bleeds either side of the reheat, or pushing both of them
% to the LP side, all land within a quarter of a point of each other. This
% is another flat direction, much like the reheat pressure.
%
% The shared-tap arrangement wins, but it wins narrowly and it wins on
% hardware rather than on efficiency: sharing a pressure between the reheat
% and the high bleed means one fewer tap on the turbine casing and one
% fewer state to draw.
%
% -> we keep the shared tap arrangement, but the margin over the
%    alternatives is small and we should not overclaim it.

%% ---- Stage 9: the whole progression in one table ---------------------
% Every stage in one place. Read top to bottom it is the whole argument,
% since each row fixes something the row above it got wrong.

why = {'starting point - drawn on day one'
       'superheat to the materials ceiling'
       'raise Psg - but the exhaust goes wet'
       'reheat, placed badly, to recover quality'
       'reheat moved into its flat band'
       'one heater, placed by the rule'
       'two heaters - the design we land on'};

% Tmax comes from the config rather than being repeated seven times, so the
% progression can never drift away from the design it is supposed to end on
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

% Sanity check against the assignment: every row still has to make 150 MW,
% which the mass flow column takes care of, and the last row has to clear
% 9 states and 0.90 quality.
fprintf('THE DESIGN WE HAND ON\n');
fprintf('  Psg = %d kPa | Prh = %d kPa | Pext = [%d %d] kPa\n', ...
    cfgD.Psg, Pdesign(1), Pdesign);
fprintf('  Tmax = Trh = %g degC | 2 open FWH | eta = %.4f\n', ...
    cfgD.Tmax, eta(end));
fprintf('  states %d (need 9) | x_exit %.4f (need %.2f) | mdot %.1f kg/s\n', ...
    nst(end), xex(end), cfgD.xmin, mdo(end));

% This answers the question Stage 3 left open: how much does the finished
% design actually lean on the moisture floor we assumed? The exhaust comes
% out at 0.952 against a floor of 0.90, so the constraint is slack by about
% 0.05, and any floor between 0.88 and 0.92 gives exactly the same design.
% The number we were least sure about turns out not to have driven anything.
%
% One other thing worth noticing: mass flow goes UP as the cycle gets more
% efficient, from 90 kg/s to 108. Regeneration buys efficiency by making
% some of the steam do less work, so we need more total flow to still make
% 150 MW. A better cycle, but a physically bigger machine.
%
% These values go into cycleConfig.m as the defaults. runStudy.m picks them
% up from there, sweeps around them, and asks a constrained optimizer how
% much is still on the table.

%% ---- Every design variable in one place --------------------------------
% One table with every value the cycle depends on, so there is a single
% place to quote from instead of numbers scattered across nine stages.
% Everything here is read from the config, so it cannot drift out of date.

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
% Saves each stage figure under the number it carries in Appendix B, so the
% filenames and the figure references match. Painters keeps the lines as
% vectors so they stay sharp at whatever size we drop them in at.

figMap = { 'stage 1 - superheat',            'fig_B1_superheat'
           'stage 2 - steam generator pressure',      'fig_B2_steamGenPressure'
           'stage 4 - reheat vs no reheat',  'fig_B3_reheatComparison'
           'stage 5 - reheat temperature',   'fig_B4_reheatTemperature'
           'stage 6 - heater count',         'fig_B5_heaterCount'
           'stage 6 - low heater placement', 'fig_B6_lowHeaterPlacement'
           'stage 7 - reheat pressure',      'fig_B7_reheatPressure' };

for k = 1:size(figMap,1)
    fh = findobj('Type','figure','Name',figMap{k,1});
    if isempty(fh), continue, end       % section not run this session
    set(fh(1), 'Renderer', 'painters');
    exportgraphics(fh(1), [figMap{k,2} '.png'], 'Resolution', 300);
end
fprintf('\nexported %d Appendix B figures\n', size(figMap,1));
