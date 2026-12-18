function [strike1, dip1, rake1, strike2, dip2, rake2] = sortnodals( ...
          strike1, dip1, rake1, strike2, dip2, rake2)
% SORTNODALS Sorts pairs of nodal planes to be consistent with the 1st event.
%
% Author: Miroslav HALLO
% Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:
% strike1 - Vector of strikes for the 1st nodal plane [deg]
% dip1    - Vector of dips for the 1st nodal plane [deg]
% rake1   - Vector of rakes for the 1st nodal plane [deg]
% strike2 - Vector of strikes for the 2nd nodal plane [deg]
% dip2    - Vector of dips for the 2nd nodal plane [deg]
% rake2   - Vector of rakes for the 2nd nodal plane [deg]
%
% OUTPUT:
% strike1, dip1, rake1 - Sorted parameters for the 1st nodal plane [deg]
% strike2, dip2, rake2 - Sorted parameters for the 2nd nodal plane [deg]
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Input validation
if ~isnumeric(strike1) || ~isreal(strike1) || ~isnumeric(dip1) || ~isreal(dip1) || ...
   ~isnumeric(rake1) || ~isreal(rake1) || ~isnumeric(strike2) || ~isreal(strike2) || ...
   ~isnumeric(dip2) || ~isreal(dip2) || ~isnumeric(rake2) || ~isreal(rake2)
    error('sortnodals:InvalidInput', 'Expected real numeric arrays.');
end

if numel(strike1) <= 1
    return
end

angDiff = @(a, b) abs(mod(a - b + 180, 360) - 180);  % Shortest angle diff [0..180]

% Distance if kept vs swapped relative to the 1st event (vectorized)
dKeep = angDiff(strike1, strike1(1)) + abs(dip1 - dip1(1)) + angDiff(rake1, rake1(1)) + ...
        angDiff(strike2, strike2(1)) + abs(dip2 - dip2(1)) + angDiff(rake2, rake2(1));

dSwap = angDiff(strike2, strike1(1)) + abs(dip2 - dip1(1)) + angDiff(rake2, rake1(1)) + ...
        angDiff(strike1, strike2(1)) + abs(dip1 - dip2(1)) + angDiff(rake1, rake2(1));

idx = dSwap < dKeep;

% Swap elements where dSwap is smaller
[strike1(idx), strike2(idx)] = deal(strike2(idx), strike1(idx));
[dip1(idx), dip2(idx)] = deal(dip2(idx), dip1(idx));
[rake1(idx), rake2(idx)] = deal(rake2(idx), rake1(idx));

end
