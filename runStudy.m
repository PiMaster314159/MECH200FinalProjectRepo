%% MECH 200 final project - study driver
% Picks up the design designIteration.m built, which is sitting in
% cycleConfig.m as the defaults, reports on it properly, and then asks a
% constrained optimizer how much is still on the table.
%
% The split between the two files is deliberate. designIteration.m places
% the design using coarse sweeps and standard design rules, and never
% claims a number is optimal. Fine-tuning happens here, so this is the only
% place fmincon shows up.
%
% Run sections individually (ctrl+enter). Requires XSteam.m on the path.
clear; clc;

%% ---- Baseline design point ---------------------------------------------
% Initialize cycle + run
cfg = cycleConfig();
R   = cycleSolve(cfg);

% Print Results
fprintf('BASELINE\n');
fprintf('  eta_th     = %.4f (%.2f%%)\n', R.eta, 100*R.eta);
fprintf('  eta_II     = %.4f\n', R.etaII);
fprintf('  w_net      = %.1f kJ/kg\n', R.wNet);
fprintf('  mdot       = %.1f kg/s  (%.3e kg/h)\n', R.mdot, R.mdot*3600);
fprintf('  x_exit     = %.4f\n', R.x_exit);
fprintf('  y          = [%s]\n', sprintf('%.4f ', R.y));
fprintf('  checks: 1st law %+.2e | entropy %+.2e | min sigma %+.2e\n', ...
    R.checks.firstLaw, R.checks.entropy, R.checks.minSigma);
disp(R.states);

% Entropy generation, ranked. This is our second law accounting.
% Get names of each component
sn = fieldnames(R.sigma);
% Get corresponding sigma
sv = cellfun(@(f) R.sigma.(f), sn);
% Rank each component in terms of sigma
[sv, ix] = sort(sv, 'descend');

% Build it as a real table rather than printing line by line, so it can be
% copied straight out. Gouy-Stodola turns each sigma into the work it cost
% us: W_lost = TL*sigma.
sigmaTable = table(sn(ix), sv, cfg.TL*sv, ...
    'VariableNames', {'component','sigma_kJ_per_kgK','lostWork_kJ_per_kg'});
fprintf('\nENTROPY GENERATION, ranked\n');
disp(sigmaTable);

% Write both tables to disk so we never have to retype a number by hand.
writetable(R.states,   'baseline_states.csv');
writetable(sigmaTable, 'baseline_entropy.csv');

%% ---- Cycle figures -----------------------------------------------------
% The three diagrams the assignment asks for, drawn to scale with the vapor
% dome underneath and every state numbered. Numbers match the state column
% of R.states, so the table and the figures can be read side by side.
%
% Both volume axes are logarithmic. Specific volume runs from 0.001 m^3/kg
% in the feedwater to 40 m^3/kg at the condenser inlet, which is more than
% four orders of magnitude, and on a linear axis the whole liquid side of
% the cycle collapses onto the y-axis.

figs = [plotCycle(cfg, R), plotPumpDetail(cfg, R)];

% Painters keeps the lines as vectors so they stay sharp at whatever size
names = {'fig_Pv','fig_Tv','fig_Ts','fig_pumps'};
for k = 1:numel(figs)
    set(figs(k), 'Renderer', 'painters');
    exportgraphics(figs(k), [names{k} '.png'], 'Resolution', 300);
end
fprintf('\nwrote %s\n', strjoin(strcat(names, '.png'), ', '));

% The pump legs are in the legend of all three diagrams but essentially
% invisible on the T-s and T-v ones, running from 0.005% to 0.5% of the
% plot diagonal. That is correct rather than a drawing fault, since liquid
% water is nearly incompressible, so a pump moves the state a long way in
% pressure and almost nowhere in entropy or volume. It is the same reason
% w_pump is only 1.6% of w_turb. They ARE visible on the P-v diagram, where
% pressure is an axis.
%
% fig_pumps.png magnifies them rather than exaggerating them, which would
% have broken the drawn-to-scale requirement.

%% ---- Optimizer ---------------------------------------------------------
% x = [Psg, Prh, Pe2], with Prh tied to Pext(1).
% Ordering enforced by linear constraints; quality by nonlinear constraint.
%
% Everything below runs in SCALED variables z = x./scale, so all three
% pressures come out O(1). Unscaled, this quit after one iteration and
% handed back the starting point: deta/dPsg is around 1e-6 per kPa, and
% fmincon's default finite-difference step only nudges Psg by ~2e-4 kPa, so
% the gradient it measured was smaller than XSteam's own convergence noise.
% Scaling plus a deliberately large finite-difference step fixed it.

% Nominal magnitude of each design variable
scale = [16000, 3500, 350];

% Starting guesses, scaled - z0 comes out as [1 1 1]
z0  = [16000, 3500,  350] ./ scale;
% Lower bounds
lbz = [ 8000,  500,   60] ./ scale;
% Upper bounds - Psg deliberately raised past critical, so the subcritical
% limit gets enforced by the constraint instead of quietly by the bound
ubz = [30000, 12000, 4000] ./ scale;

% Ensure proper pressure gradient. Margins keep the pressures strictly
% ordered so cycleSolve does not reject the point outright. In scaled space
% A_z = A_x*diag(scale), which is where these numbers come from.
% Psg > Prh > Pe2, with margins
A = [-16000   3500      0;      % Prh - Psg  <= -500
          0  -3500    350];     % Pe2 - Prh <= -200
bvec = [-500; -200];

% Maximize efficiency. fmincon only minimizes, hence the negative sign.
% Both wrappers unscale before handing real pressures to the cycle code.
objz = @(z) -objEta(z .* scale);

% Ensure quality legal, stay subcritical, and keep the vapor dome wide
% enough to draw. That last one is what stops Psg running to the critical
% point - see cfg.sfgMin.
nlcz = @(z) qualityCon(z .* scale);

% Report where the dome constraint puts the pressure ceiling, so the number
% is visible rather than buried inside a constraint function
Pw = steamProps();
pscan = 12000:25:22000;
sfgscan = arrayfun(@(p) Pw.sg(p) - Pw.sf(p), pscan);
Psg_max = pscan(find(sfgscan >= cfg.sfgMin, 1, 'last'));
fprintf('\nconstraint ceilings\n');
fprintf('  critical pressure (from steam tables) = %.0f kPa\n', cfg.Pcrit);
fprintf('  sfg >= %.2f kJ/kg-K puts our Psg ceiling at %.0f kPa\n', ...
    cfg.sfgMin, Psg_max);

% Build fmincon options struct. The finite-difference step is the one that
% matters - 1e-3 in scaled space is about 16 kPa on Psg, which moves eta by
% enough to actually measure.
opts = optimoptions('fmincon', ...
    'Display','iter', 'Algorithm','sqp', ...
    'FiniteDifferenceStepSize', 1e-3, ...
    'OptimalityTolerance', 1e-8, ...
    'StepTolerance', 1e-12, ...
    'MaxFunctionEvaluations', 2000);

% Optimize, then unscale the answer back into kPa
[zopt, fopt, exitflag, output] = fmincon(objz, z0, A, bvec, [], [], ...
    lbz, ubz, nlcz, opts);
xopt = zopt .* scale;

% Do not trust a result the solver itself is unhappy with
if exitflag <= 0
    warning('optimizer did not converge (exitflag %d)', exitflag);
end

fprintf('\nOPTIMUM  (%d function evaluations)\n', output.funcCount);
fprintf('  Psg  = %.0f kPa\n  Prh = %.0f kPa\n  Pe2 = %.0f kPa\n', xopt);
fprintf('  eta = %.4f\n', -fopt);

% Re-solve at the optimum to pull out the numbers fmincon does not return
ropt = cycleSolve(cycleConfig('Psg',xopt(1),'Prh',xopt(2), ...
                              'Pext',[xopt(2) xopt(3)]));
fprintf('  x_exit = %.4f  |  mdot = %.1f kg/s\n', ropt.x_exit, ropt.mdot);
fprintf('  gain over the designIteration starting point: %+.4f\n', -fopt - R.eta);

% Which constraint is actually doing the work? The moisture floor was the
% assumption we were least sure of, so re-run against three different
% floors and see whether the answer moves at all.
fprintf('\n  sensitivity to the moisture floor\n');
for xm = [0.88 0.90 0.92]
    nlcx = @(z) qualityCon(z .* scale, xm);
    [zx, fx] = fmincon(objz, z0, A, bvec, [], [], lbz, ubz, nlcx, ...
        optimoptions(opts,'Display','off'));
    fprintf('    xmin = %.2f -> Psg %5.0f | Prh %5.0f | Pe2 %4.0f | eta %.4f\n', ...
        xm, zx .* scale, -fx);
end

% All three come back identical, because the constraint that binds here is
% the dome width ceiling and not moisture. The number we were least
% confident about turns out not to move the answer at all.
%
% The dome floor is the opposite story - it IS the active constraint, so it
% sets the answer. Sweep that one too.
fprintf('\n  sensitivity to the dome-width floor (this one binds)\n');
for sm = [0.8 1.0 1.2 1.5]
    nlcs = @(z) domeCon(z .* scale, sm);
    [zs, fs] = fmincon(objz, z0, A, bvec, [], [], lbz, ubz, nlcs, ...
        optimoptions(opts,'Display','off'));
    fprintf('    sfgMin = %.1f -> Psg %5.0f | eta %.4f\n', sm, zs(1)*scale(1), -fs);
end

%% ---- Grid search cross-check -------------------------------------------
% Brute force sweep over the same three variables, no gradients involved.
% A grid cannot get stuck at its starting point the way the unscaled solver
% did, so two independent methods agreeing is a much stronger result than
% either one alone. Around 8000 solves, roughly 30 seconds.

Psgv  = linspace(10000, 22000, 25);   % up past the ceiling, so it can bind
Prhv = linspace( 1000,  8000, 20);
Pe2v = linspace(  100,  1200, 16);

% E holds eta at every feasible grid point and NaN everywhere else. Kept
% around because it is what we would contour to show the design space.
best  = -inf;
xbest = [NaN NaN NaN];
E = nan(numel(Psgv), numel(Prhv), numel(Pe2v));

% Dome width only depends on Psg, so evaluate it once per outer loop rather
% than once per grid point
sfgAt = arrayfun(@(p) Pw.sg(p) - Pw.sf(p), Psgv);

for ia = 1:numel(Psgv)
    % Same dome ceiling fmincon is working against
    if isnan(sfgAt(ia)) || sfgAt(ia) < cfg.sfgMin, continue, end
    for ib = 1:numel(Prhv)
        for ic = 1:numel(Pe2v)
            % Same ordering margins the optimizer uses. Skip early so we
            % are not paying XSteam for points already known to be illegal.
            if Prhv(ib) >= Psgv(ia)-500 || Pe2v(ic) >= Prhv(ib)-200
                continue
            end
            r = cycleSolve(cycleConfig('Psg',Psgv(ia),'Prh',Prhv(ib), ...
                                       'Pext',[Prhv(ib) Pe2v(ic)]));
            % Enforce the moisture floor here too, so the grid is searching
            % the same feasible set fmincon is
            if r.ok && r.x_exit >= cfg.xmin
                E(ia,ib,ic) = r.eta;
                if r.eta > best
                    best  = r.eta;
                    xbest = [Psgv(ia) Prhv(ib) Pe2v(ic)];
                end
            end
        end
    end
end

fprintf('\nGRID BEST\n');
fprintf('  Psg  = %.0f kPa\n  Prh = %.0f kPa\n  Pe2 = %.0f kPa\n', xbest);
fprintf('  eta = %.4f\n', best);

% Compare against fmincon, if that section has been run this session. The
% grid only resolves down to its own step size, so landing within one step
% is the most we can ask of it.
if exist('xopt','var')
    fprintf('  vs fmincon: d_eta = %+.5f | dP = [%+.0f %+.0f %+.0f] kPa\n', ...
        best - (-fopt), xbest - xopt);
end

%% ---- helpers ------------------------------------------------------------
% Create eta function given pressure inputs
function e = objEta(x)
    c = cycleConfig('Psg',x(1),'Prh',x(2),'Pext',[x(2) x(3)]);
    r = cycleSolve(c);
    % Hand back a hard penalty on an infeasible config so the optimizer
    % steers away from it instead of tripping over a NaN
    if r.ok && isfinite(r.eta), e = r.eta; else, e = -1; end
end

% Create quality function, ensuring legal behavior. fmincon expects the
% c <= 0 form, so each entry is written as (limit - actual) or vice versa.
% Each one is then divided by its own limit so both come out as fractions -
% raw, the quality entry is O(0.01) and the pressure entry is O(1000), and
% one ConstraintTolerance cannot police both. Unnormalized, the moisture
% constraint is effectively ignored.
function [c, ceq] = qualityCon(x, xm)
    ceq = [];   % no equality constraints in this problem
    cfgL = cycleConfig('Psg',x(1),'Prh',x(2),'Pext',[x(2) x(3)]);
    % Floor defaults to the config value; passing it in lets us test how
    % much the answer depends on that assumption
    if nargin < 2, xm = cfgL.xmin; end
    r = cycleSolve(cfgL);
    if ~r.ok
        c = [1; 1; 1];                                  % infeasible - all violated
        return
    end

    % Dome width at the steam generator pressure. Written directly rather than as a
    % pressure ceiling so no search is needed - we constrain the thing we
    % actually care about. Above the critical point XSteam returns NaN for
    % both, which we map to a fully violated constraint.
    Pw = steamProps();
    sfg = Pw.sg(x(1)) - Pw.sf(x(1));
    if isnan(sfg), sfg = 0; end

    c = [(xm - r.x_exit)          / xm;                 % x_exit >= xmin
         (x(1) - cfgL.Pcrit)      / cfgL.Pcrit;         % stay subcritical
         (cfgL.sfgMin - sfg)      / cfgL.sfgMin];       % keep the dome drawable
end

% Same constraints, but with the dome floor passed in instead of taken from
% the config - used to show how much the answer depends on that choice.
function [c, ceq] = domeCon(x, sm)
    [c, ceq] = qualityCon(x);
    cfgL = cycleConfig('Psg',x(1));
    Pw   = steamProps();
    sfg  = Pw.sg(x(1)) - Pw.sf(x(1));
    if isnan(sfg), sfg = 0; end
    c(3) = (sm - sfg) / sm;                             % override the floor
end
