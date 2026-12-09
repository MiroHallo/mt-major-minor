function [Strikes, Dips, Rakes, ISO, CLVD, DC] = decomposition(MT)
% DECOMPOSITION Determines source components from a 3x3 seismic moment tensor
% defined in Cartesian coordinates by Aki and Richards (North, East, Down).
% 
% Author: Miroslav HALLO
% 
% Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~isequal(size(MT), [3, 3])
    error('decomposition:InvalidSize', ...
          'Expected 3x3 matrix, got size [%s].', num2str(size(MT)));
end
Strikes = zeros(1,2);
Dips = zeros(1,2);
Rakes = zeros(1,2);
ISO = 0.0;
CLVD = 0.0;
DC = 0.0;

% Check for zero matrix
max_eig_MT = max(abs(eig(MT)));
if max_eig_MT == 0
    return
end

% Volumetric part and deviatoric moment tensor
Trace = trace(MT) / 3;
ISO = Trace / max_eig_MT;
MTdev = MT - diag([Trace Trace Trace]);

% Check if deviatoric part is zero (pure isotropic source)
max_eig_dev = max(abs(eig(MTdev)));
if max_eig_dev <= 100 * eps(max_eig_MT)
    return
end

% Eigenvalues and eigenvectors of deviatoric tensor (sorted ascending)
[V, D] = eig(MTdev);
[eigv, eigi] = sort(diag(D));

% For two nodal planes
for nod = 1 : 2
    % Fault normal and displacement direction
    if nod == 1  % First Solution (n+, u-)
        n1 = V(:, eigi(1)) + V(:, eigi(3));
        n1 = n1 / norm(n1, 2);
        u1 = V(:, eigi(1)) - V(:, eigi(3));
        u1 = u1 / norm(u1, 2);
    else  % Second Solution (n-, u+)
        n1 = V(:, eigi(1)) - V(:, eigi(3));
        n1 = n1 / norm(n1, 2);
        u1 = V(:, eigi(1)) + V(:, eigi(3));
        u1 = u1 / norm(u1, 2);
    end

    % Fault normal (negative z-component)
    if n1(3) > 0
        n1 = -n1;
    end
    % Correct for right sense of displacement
    if (n1'*MT*u1 + u1'*MT*n1) < 0
        u1 = -u1;
    end

    % Strike
    Strikes(nod) = 180 * atan2(-n1(1), n1(2)) / pi;
    if Strikes(nod) < 0
        Strikes(nod) = 360 + Strikes(nod);
    end

    % Dip
    Dips(nod) = acosd(abs(n1(3)));

    % Rake
    hStrike = [cosd(Strikes(nod)), sind(Strikes(nod)), 0];
    Rakes(nod) = acosd(dot(hStrike, u1));
    if u1(3) > 0
        Rakes(nod) = -Rakes(nod);
    end

end

% Relative fractions of CLVD and DC components
[~, minI] = min(abs(eigv));
epsilon = eigv(minI) / max(abs(eigv));
CLVD = -2.0 * epsilon * (1.0 - abs(ISO));
DC = 1.0 - abs(CLVD) - abs(ISO);

end
