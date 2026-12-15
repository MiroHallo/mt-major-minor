function mt_mat = vec2ten(mt_vec)
% VEC2TEN Converts a seismic moment tensor shape from a 6-component vector
% [M11, M22, M33, M12, M13, M23] into a 3x3 symmetric matrix.
% Works for both Harvard and Aki & Richards.
%
% Author: Miroslav HALLO
% Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:
% mt_vec - 1x6 vector of seismic moment tensor
%
% OUTPUT:
% mt_mat - 3x3 symmetric matrix of seismic moment tensor
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Input validation
if ~isvector(mt_vec) || numel(mt_vec) ~= 6
    error('vec2ten:InvalidSize', ...
          'Expected 6 components, got size [%s].', num2str(size(mt_vec)));
end

% Reorder:
mt_mat = [mt_vec(1), mt_vec(4), mt_vec(5); ...
          mt_vec(4), mt_vec(2), mt_vec(6); ...
          mt_vec(5), mt_vec(6), mt_vec(3)];

end
