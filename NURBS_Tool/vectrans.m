function dd = vectrans(vector)
%% Definition of input and output parameters
%=================================================================================================================%
% VECTRANS: Transformation matrix for a translation.
%
% Calling Sequence:
%   st = vectrans(tvec)
%
% INPUT:
%   tvec: A vectors defining the translation along the x,y and z axes. i.e. [tx, ty, ty]
%
% OUTPUT:
%   st: Translation Transformation Matrix
%
% Description:
%   Returns a (4x4) Transformation matrix for translation.
%
%   The matrix is:
%
%         [ 1   0   0   tx ]
%         [ 0   1   0   ty ]
%         [ 0   0   1   tz ]
%         [ 0   0   0   1  ]
%
% Example 1:
%   Translate the NURBS line (0.0,0.0,0.0) - (1.0,1.0,1.0) by 3 along
%   the x-axis, 2 along the y-axis and 4 along the z-axis.
%   line = NURBSline([0.0 0.0 0.0],[1.0 1.0 1.0]);
%   trans = vectrans([3.0 2.0 4.0]);
%   tline = nrbtform(line, trans);
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if nargin < 1
    error('Translation vector required');
end
v = [vector(:);0;0];
dd = [1 0 0 v(1); 0 1 0 v(2); 0 0 1 v(3); 0 0 0 1];
%-----------------------------------------------------------------------------------------------------------------%
end