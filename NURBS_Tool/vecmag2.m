function mag = vecmag2(vec)
%% Definition of input and output parameters
%=================================================================================================================%
% VECMAG2: Squared magnitude of a set of vectors.
% 
% Calling Sequence:
%   mvec = vecmag2(vec)
% 
% INPUT:
%   vec:An array of column vectors represented by a matrix of
% 		size (dim,nv), where dim is the dimension of the vector and
% 		nv the number of vectors.
%
% OUTPUT:
%   mvec: Squared magnitude of the vectors, vector of size (1,nv).
% 
% Description:
%   Determines the squared magnitude of the vectors.
% 
% Example 1:
%   Find the squared magnitude of the two vectors (0.0,2.0,1.3)
%   and (1.5,3.4,2.3)
%   mvec = vecmag2([0.0 1.5; 2.0 3.4; 1.3 2.3]);
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
mag = sum(vec.^2);
%-----------------------------------------------------------------------------------------------------------------%
end