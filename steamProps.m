function P = steamProps()
% STEAMPROPS    Function-handle wrapper over XSteam.
%
% Project uses kPa / degC / kJ per kg / kJ per kg-K. XSteam wants bar, so the
% conversion lives here and nowhere else - nothing downstream should ever call
% XSteam directly.
%
% In the comments below, p = pressure (kPa), T = temp (degC), h = enthalpy, s =
% entropy, v = specific volume - matching the argument names of each handle.

b = @(p) p/100; % kPa -> bar

% ===== Saturation properties =============================================
% These are all keyed off pressure, except Psat which goes the other way
P.hf   = @(p)   XSteam('hL_p',   b(p));     % sat liquid h
P.sf   = @(p)   XSteam('sL_p',   b(p));     % sat liquid s
P.vf   = @(p)   XSteam('vL_p',   b(p));     % sat liquid v
P.hg   = @(p)   XSteam('hV_p',   b(p));     % sat vapor h
P.sg   = @(p)   XSteam('sV_p',   b(p));     % sat vapor s
P.vg   = @(p)   XSteam('vV_p',   b(p));     % sat vapor v
P.Tsat = @(p)   XSteam('Tsat_p', b(p));     % sat temp from p
P.Psat = @(T)   XSteam('psat_T', T) * 100;  % sat pressure from T, kPa

% ===== Critical point ====================================================
% Read out of the tables, not typed in, so it stays consistent with whatever
% property source this file wraps.
%
% DO NOT round this to 373.946. XSteam guards psat_T with T < 647.096 K
% strictly, and 647.096 K is 373.946 degC exactly, so asking AT the critical
% temperature returns NaN and takes Pcrit with it. The extra digit is the last
% temperature it will actually evaluate, and it still reproduces the IAPWS
% critical pressure to six figures.
P.Tcrit = 373.9459;                         % IAPWS critical temp, degC
P.Pcrit = XSteam('psat_T', P.Tcrit) * 100;  % ~22064 kPa

% ===== Two-property lookups ==============================================
P.h_pT = @(p,T) XSteam('h_pT', b(p), T);    % enthalpy from p and T
P.s_pT = @(p,T) XSteam('s_pT', b(p), T);    % entropy from p and T
P.h_ps = @(p,s) XSteam('h_ps', b(p), s);    % enthalpy from p and s
P.s_ph = @(p,h) XSteam('s_ph', b(p), h);    % entropy from p and h
P.T_ph = @(p,h) XSteam('T_ph', b(p), h);    % temp from p and h
P.v_ph = @(p,h) XSteam('v_ph', b(p), h);    % specific volume from p and h

% Quality. XSteam returns NaN outside the dome; map that to 1 for superheated so
% the moisture constraint does not spuriously trip.
P.x_ph = @(p,h) qual(b(p), h);

end

% =========================================================================
function x = qual(pbar, h)
% Quality at (p,h) with the out-of-dome NaN replaced by 0 or 1. Takes pressure
% in BAR - it is only ever called from the handle above, which has already done
% the conversion.
    x = XSteam('x_ph', pbar, h);
    if isnan(x)
        if h > XSteam('hV_p', pbar)
            x = 1;      % superheated
        else
            x = 0;      % subcooled liquid
        end
    end
end
