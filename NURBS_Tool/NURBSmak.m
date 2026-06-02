function NURBS = NURBSmak(coefs,knots)
%% Definition of input and output parameters
%=================================================================================================================%
% NRBMAK: Construct the NURBS structure by the given control points and the knots.
%
% INPUT:
%
%   coefs: Control points with weights (Pw), these can be either Cartesian or homogeneous coordinates.
%
% 		For a curve the control points are represented by a matrix of size (dim,nu), for a surface a 
%       multidimensional array of size (dim,nu,nv), for a volume a multidimensional array of size
%       (dim,nu,nv,nw). Where nu is number of points along the parametric U direction, nv the number of
% 		points along the V direction and nw the number of points along the W direction.
% 		dim is the dimension. Valid options are
% 		
% 		2 .... (x,y)        2D Cartesian coordinates
% 		3 .... (x,y,z)      3D Cartesian coordinates
% 		4 .... (wx,wy,wz,w) 4D homogeneous coordinates
%
%   example1:
%       pnts = [0.5 1.5 4.5 3.0 7.5 6.0 8.5;  the first crow is the x coordinate;
%               3.0 5.5 5.5 1.5 1.5 4.0 4.5;  the second crow is the y coordinate;
%               0.0 0.0 0.0 0.0 0.0 0.0 0.0;  the third crow is the z coordinate;
%                 1   2   3   1   1   1   2]; the firth row is the corresponding weight of each control point.
%       pnts = zeros(3,5,5); the first 5 denotes the u parametric direction;
%       the second 5 denots the v parametric direction. even if the input does
%       not contain the weights, and the output NURBS.coefs will automatically
%       give the weights (1 1 1 ....);
%       pnts(:,:,1) = [ 0.0  3.0  5.0  8.0 10.0;
%                       0.0  0.0  0.0  0.0  0.0;
%                     2.0  2.0  7.0  7.0  8.0];
%       pnts(:,:,2) = [ 0.0  3.0  5.0  8.0 10.0;
%                       3.0  3.0  3.0  3.0  3.0;
%                     0.0  0.0  5.0  5.0  7.0];
%       pnts(:,:,3) = [ 0.0  3.0  5.0  8.0 10.0;
%                       5.0  5.0  5.0  5.0  5.0;
%                       0.0  0.0  5.0  5.0  7.0];
%       pnts(:,:,4) = [ 0.0  3.0  5.0  8.0 10.0;
%                       8.0  8.0  8.0  8.0  8.0;
%                       5.0  5.0  8.0  8.0 10.0];
%       pnts(:,:,5) = [ 0.0  3.0  5.0  8.0 10.0;
%                      10.0 10.0 10.0 10.0 10.0;
%                       5.0  5.0  8.0  8.0 10.0];
%
%   knots: Non-decreasing knot sequence spanning the interval [0.0,1.0]. It's assumed that the geometric 
%       entities are clamped to the start and end control points by knot multiplicities equal to
%       the spline order (open knot vector). For curve knots form a vector and for surfaces (volumes)
%       the knots are stored by two (three) vectors for U and V (and W) in a cell structure {uknots vknots} 
%       ({uknots vknots wknots}). {uknots vknots wknots}, 1*numel(parametric directions containing u,v and w)
%       cell array; and each sub element in the cell, like uknots, also
%       corresponds to an array, 1*numel(controlpoints in the corresponding direction)
%
% OUTPUT:
%
%   NURBS 	: Data structure for representing a NURBS entity
%
% NURBS Structure:
%
%   Both curves and surfaces are represented by a structure that is compatible with the Spline Toolbox
%   provided by Mathworks
% 	NURBS.form   : Type name 'B-NURBS';
% 	NURBS.dim    : Dimension of the control points;(x,y,z,w)
% 	NURBS.number : Number of Control points; (in three parametic directions, u, v, w)
%   NURBS.coefs  : Control Points; one parametic direction (dim,nu),two (dim,nu,nv),three(dim,nu,nv,nw)
%   NURBS.order  : Order of the spline; numel(knots)-numel(nu)=p+1(degree+1)=order
%   NURBS.knots  : Knot sequence;one parametic direction knotU (it is a matrix not a cell) two{knotU knotV}
%                  three{knotU knotV knotW}
%
%   Note: the control points are always converted and stored within the NURBS structure as 4D homogeneous
%         coordinates. A curve is always stored along the U direction, and the vknots element is an empty 
%         matrix. For a surface the spline order is a vector [du,dv] containing the order along the U and 
%         V directions respectively. For a volume the order is a vector [du dv dw].
%         Recall that order = degree + 1.
%
% Description: This function is used as a convenient means of constructing the NURBS data structure. Many
%         of the other functions in the toolbox rely on the NURBS structure been correctly defined as
%         shown above. The NURBSmak not only constructs the proper structure, but also checks for consistency.
%         The user is still free to build his own structure, in fact a few functions in the toolbox do this 
%         for convenience.
%
% Example 1:
%   coefs = [0.5 1.5 4.5 3.0 7.5 6.0 8.5;
%           3.0 5.5 5.5 1.5 1.5 4.0 4.5;
%           0.0 0.0 0.0 0.0 0.0 0.0 0.0;
%             1   2   3   1   1   1   2];
%   knots = [0 0 0 1/4 1/2 3/4 3/4 1 1 1];
%   NURBS = NURBSmak(coefs,knots);
% NURBS = 
% 
%       form: 'B-NURBS'
%        dim: 4
%     number: 7
%      coefs: [4×7 double]
%      knots: [0 0 0 0.2500 0.5000 0.7500 0.7500 1 1 1]
%      order: 3
%
% Example 2:
%   coefs = zeros(3,5,5);
%   coefs(:,:,1) = [ 0.0  3.0  5.0  8.0 10.0;
%                    0.0  0.0  0.0  0.0  0.0;
%                    2.0  2.0  7.0  7.0  8.0];
%   coefs(:,:,2) = [ 0.0  3.0  5.0  8.0 10.0;
%                    3.0  3.0  3.0  3.0  3.0;
%                    0.0  0.0  5.0  5.0  7.0];
%   coefs(:,:,3) = [ 0.0  3.0  5.0  8.0 10.0;
%                    5.0  5.0  5.0  5.0  5.0;
%                    0.0  0.0  5.0  5.0  7.0];
%   coefs(:,:,4) = [ 0.0  3.0  5.0  8.0 10.0;
%                    8.0  8.0  8.0  8.0  8.0;
%                    5.0  5.0  8.0  8.0 10.0];
%   coefs(:,:,5) = [ 0.0  3.0  5.0  8.0 10.0;
%                   10.0 10.0 10.0 10.0 10.0;
%                    5.0  5.0  8.0  8.0 10.0];
%   knots{1} = [0 0 0 1/3 2/3 1 1 1];
%   knots{2} = [0 0 0 1/3 2/3 1 1 1];
%   NURBS = NURBSmak(coefs,knots);
% 
% NURBS = 
% 
%       form: 'B-NURBS'
%        dim: 4
%     number: [5 5]
%      coefs: [4×5×5 double]
%      knots: {[0 0 0 0.3333 0.6667 1 1 1]  [0 0 0 0.3333 0.6667 1 1 1]}
%      order: [3 3]
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
NURBS = struct ('form', 'B-NURBS', 'dim', 4, 'number', [], 'coefs', [], 'knots', [], 'order', []);
NURBS.form = 'B-NURBS';
NURBS.dim  = 4;
np = size(coefs);
dim = np(1);
if iscell(knots)
    if size(knots,2) == 3 % constructing a volume
        if (numel(np) == 3)
            np(4) = 1;
        elseif (numel(np)==2)
            np(3:4) = 1;
        end
        NURBS.number = np(2:4);
        if (dim < 4)%%%%%%%
            NURBS.coefs = repmat([0.0 0.0 0.0 1]',[1 np(2:4)]);
            NURBS.coefs(1:dim,:,:,:) = coefs;
%           %弯管用-----%
%             NURBS.coefs(4,:,2,:)=1/sqrt(2);
%             NURBS.coefs(4,:,4,:)=1/sqrt(2);
%             NURBS.coefs(4,:,6,:)=1/sqrt(2);
%             NURBS.coefs(4,:,8,:)=1/sqrt(2);
%             NURBS.coefs(4,:,:,4)=NURBS.coefs(4,:,:,4)*1/sqrt(2);
%           桥型结构用-------%
%             NURBS.coefs(4,:,2,:) = 1/sqrt(2);
%             NURBS.coefs(4,:,4,:) = 1/sqrt(2);
        else
            NURBS.coefs = coefs;
        end
        uorder = size(knots{1},2)-np(2);
        vorder = size(knots{2},2)-np(3);
        worder = size(knots{3},2)-np(4);
        uknots = sort(knots{1});
        vknots = sort(knots{2});
        wknots = sort(knots{3});
        NURBS.knots = {uknots vknots wknots};
        NURBS.order = [uorder vorder worder];
    elseif size(knots,2) == 2 % constructing a surface
        if (numel(np)==2); np(3) = 1; end
        NURBS.number = np(2:3);
        if (dim < 4)
            NURBS.coefs = repmat([0.0 0.0 0.0 1.0]',[1 np(2:3)]);
            NURBS.coefs(1:dim,:,:) = coefs;
        else
            NURBS.coefs = coefs;
        end
        uorder = size(knots{1},2)-np(2);
        vorder = size(knots{2},2)-np(3);
        uknots = sort(knots{1});
        vknots = sort(knots{2});
        NURBS.knots = {uknots vknots};
        NURBS.order = [uorder vorder];
    end  
else    % constructing a curve
    NURBS.number = np(2);
    if (dim < 4)
        NURBS.coefs = repmat([0.0 0.0 0.0 1.0]',[1 np(2)]);
        NURBS.coefs(1:dim,:) = coefs;
    else
        NURBS.coefs = coefs;
    end
    order = size (knots,2) - np(2);
    NURBS.order = order;
    knots = sort(knots);
    NURBS.knots = knots;
end
%-----------------------------------------------------------------------------------------------------------------%
end