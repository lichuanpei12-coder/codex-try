function rx = vecrot(angle, vector)
%% Definition of input and output parameters
%=================================================================================================================%
% VECROT: Transformation matrix for a rotation around the axis given by a vector. 
% 
% Calling Sequence:
%   rx = vecrot (angle, vector);
% 
% INPUT:
%   angle : rotation angle defined in radians
%   vector: vector defining the rotation axis
%
% OUTPUT:
%   rx: (4x4) Transformation matrix.
% 
% Description:
%   Return the (4x4) Transformation matrix for a rotation about the axis
%   defined by vector, and by the given angle.
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
% Normalize the vector
vec = vector / norm (vector);
sn = sin (angle);
cn = cos (angle);
rx = [cn+vec(1)^2*(1-cn), vec(1)*vec(2)*(1-cn)-vec(3)*sn, vec(1)*vec(3)*(1-cn)+vec(2)*sn, 0; 
      vec(1)*vec(2)*(1-cn)+vec(3)*sn, cn+vec(2)^2*(1-cn), vec(2)*vec(3)*(1-cn)-vec(1)*sn, 0; 
      vec(1)*vec(3)*(1-cn)-vec(2)*sn, vec(2)*vec(3)*(1-cn)+vec(1)*sn, cn+vec(3)^2*(1-cn), 0; 
      0 0 0 1];
%-----------------------------------------------------------------------------------------------------------------%
end