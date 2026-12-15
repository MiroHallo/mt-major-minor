function [Strikes, Dips, Rakes, ISO, CLVD, DC] = decomposition(MT)
% DECOMPOSITION Determines ISO, CLVD, DC source components from
% a 3x3 seismic moment tensor defined in Cartesian coordinates
% by Aki and Richards (North, East, Down).
%
% Author: Miroslav HALLO
% Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:
% MT - 3x3 symmetric moment tensor matrix (Aki and Richards)
%
% OUTPUT:
% Strikes - 1x2 vector of strikes for both nodal planes [deg]
% Dips - 1x2 vector of dips for both nodal planes [deg]
% Rakes - 1x2 vector of rakes for both nodal planes [deg]
% ISO - Volumetric (isotropic) part [-1 to 1] (negative is implosion)
% CLVD - Compensated Linear Vector Dipole part [-1 to 1] (negative is rupture closing)
% DC - Double-couple part [0 to 1]
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Input validation
if ~isnumeric(MT) || ~isreal(MT)
    error('decomposition:InvalidInput', ...
          'Expected a real numeric matrix.');
end
if ~isequal(size(MT), [3, 3])
    error('decomposition:InvalidSize', ...
          'Expected 3x3 matrix, got size [%s].', num2str(size(MT)));
end
if any(~isfinite(MT(:)))
    error('decomposition:NonFiniteInput', ...
          'Input moment tensor contains NaN or Inf values.');
end

% Allocation
Strikes = zeros(1,2);
Dips = zeros(1,2);
Rakes = zeros(1,2);
ISO = 0.0;
CLVD = 0.0;
DC = 0.0;

% Symmetrize moment tensor matrix (to be numerically safe)
MT = 0.5 * (MT + MT.');

% Check for zero matrix
max_eig_MT = max(abs(eig(MT)));
if max_eig_MT <= realmin('double')
    return
end

% Volumetric part and deviatoric moment tensor
trace_val = trace(MT) / 3;
ISO = trace_val / max_eig_MT;
MT_dev = MT - diag([trace_val trace_val trace_val]);

% Symmetrize moment tensor matrix (to be numerically safe)
MT_dev = 0.5 * (MT_dev + MT_dev.');

% Eigenvalues and eigenvectors of deviatoric tensor (not guaranteed sort order)
[V, D] = eig(MT_dev);
Lvect = diag(D);

% Check if deviatoric part is zero (pure isotropic source)
max_eig_dev = max(abs(Lvect));
if max_eig_dev <= 100 * eps(max_eig_MT)
    return
end

% Eigenvalues and eigenvectors of deviatoric tensor (sorted ascending)
[L, Li] = sort(Lvect, 'ascend');

% For two nodal planes
for nod = 1 : 2
    % Fault normal and displacement direction
    if nod == 1  % First Solution (n+, u-)
        n1 = V(:, Li(1)) + V(:, Li(3));
        u1 = V(:, Li(1)) - V(:, Li(3));
    else  % Second Solution (n-, u+)
        n1 = V(:, Li(1)) - V(:, Li(3));
        u1 = V(:, Li(1)) + V(:, Li(3));
    end
	n1 = n1 / norm(n1, 2);
	u1 = u1 / norm(u1, 2);

    % Fault normal (negative z-component)
    if n1(3) > 0
        n1 = -n1;
    end
    % Correct for right sense of displacement
    if (n1'*MT*u1 + u1'*MT*n1) < 0
        u1 = -u1;
    end

    % Strike [deg] in range [0, 360)
    Strikes(nod) = 180 * atan2(-n1(1), n1(2)) / pi;
    if Strikes(nod) < 0
        Strikes(nod) = 360 + Strikes(nod);
    end

    % Dip [deg]
    Dips(nod) = acosd(abs(n1(3)));

    % Rake [deg] in range [-180, 180]
    hStrike = [cosd(Strikes(nod)), sind(Strikes(nod)), 0];
    Rakes(nod) = acosd(dot(hStrike, u1));
    if u1(3) > 0
        Rakes(nod) = -Rakes(nod);
    end

end

% Relative fractions of CLVD and DC components
[~, minI] = min(abs(L));
epsilon = L(minI) / max(abs(L));
CLVD = -2.0 * epsilon * (1.0 - abs(ISO));
DC = 1.0 - abs(CLVD) - abs(ISO);

end
