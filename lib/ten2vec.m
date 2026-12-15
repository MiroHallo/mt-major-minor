function mt_vec = ten2vec(mt_mat)
% TEN2VEC Converts a seismic moment tensor shape from 3x3 symmetric matrix
% into a 6-component vector [M11, M22, M33, M12, M13, M23].
% Works for both Harvard and Aki & Richards.
%
% Author: Miroslav HALLO
% Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:
% mt_mat - 3x3 symmetric matrix of seismic moment tensor
%
% OUTPUT:
% mt_vec - 1x6 vector of seismic moment tensor
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Input validation
if ~isequal(size(mt_mat), [3, 3])
    error('ten2vec:InvalidSize', ...
          'Expected 3x3 matrix, got size [%s].', num2str(size(mt_mat)));
end

% Reorder:
mt_vec = [mt_mat(1, 1), mt_mat(2, 2), mt_mat(3, 3), ...
          mt_mat(1, 2), mt_mat(1, 3), mt_mat(2, 3)];

end
