function curve = NURBSline(p1,p2)
%=================================================================================================================%
% NURBSline: Construct a straight line.
%
% Calling Sequence:
% 
%   crv = nrbline()
%   crv = nrbline(p1,p2)
% 
% INPUT:
%   p1: 2D or 3D cartesian coordinate of the start point.
% 
%   p2: 2D or 3D cartesian coordinate of the end point.
%
% OUTPUT:
%   crv: NURBS curve for a straight line.
% 
% Description:
% 
%   Constructs NURBS data structure for a straight line. If no rhs 
%   coordinates are included the function returns a unit straight
%   line along the x-axis.
%
% Example 1:
%   crv = NURBSline([0.0 0.0 0.0]',[5.0 4.0 2.0]');
%   NURBSplot(crv,1);
%   grid on;
%   title('3D straight line.');
%   hold off
%
% Example 2:
%   coefs = [0.0 7.5 15.0 25.0 35.0 30.0 27.5 30.0;
%            0.0 2.5  0.0 -5.0  5.0 15.0 22.5 30.0];
%   knots = [0.0 0.0 0.0 1/6 1/3 1/2 2/3 5/6 1.0 1.0 1.0];
%   geom = [NURBSmak(coefs,knots)
%           NURBSline([30.0 30.0],[20.0 30.0])
%           NURBSline([20.0 30.0],[20.0 20.0])
%           NURBSCirc(10.0,[10.0 20.0],1.5*pi,0.0)
%           NURBSline([10.0 10.0],[0.0 10.0])
%           NURBSline([0.0 10.0],[0.0 0.0])
%           NURBSCirc(5.0,[22.5 7.5])];
%   ng = length(geom);
%   for i = 1:ng
%     NURBSplot(geom(i),500);
%     hold on;
%   end
%   hold off;
%   axis equal;
%   title('2D Geometry formed by a series of NURBS curves');
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
coefs = [zeros(3,2); ones(1,2)];
if nargin < 2
  coefs(1,2) = 1.0;  
else
  coefs(1:length(p1),1) = p1(:);    
  coefs(1:length(p2),2) = p2(:);
end
knots = [0 0 1 1];
curve = NURBSmak(coefs, knots);
%-----------------------------------------------------------------------------------------------------------------%
end