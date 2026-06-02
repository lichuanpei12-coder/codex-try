function surf = NURBScylind(height,radius,center,sang,eang)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBScylind: Construct a cylinder or cylindrical patch.
%
% Calling Sequence:
%   srf = NURBScylind()
%   srf = NURBScylind(height)
%   srf = NURBScylind(height,radius)
%   srf = NURBScylind(height,radius,center)
%   srf = NURBScylind(height,radius,center,sang,eang)
%
% INPUT:
%   height	: Height of the cylinder along the axis, default 1.0
%   radius	: Radius of the cylinder, default 1.0
%   center	: Center of the cylinder, default (0,0,0)
%   sang	: Start angle relative to the origin, default 0.
%   eang	: End angle relative to the origin, default 2*pi.
%
% OUTPUT:
%   srf     : cylindrical surface patch
%
% Description:
%
%   Construct a cylinder or cylindrical patch by extruding a circular arc.
%
% demo
% srf = NURBScylind(3,1,[],3*pi/2,pi);
% NURBSplot(srf,[20,20]);
% axis equal;
% title('Cylinderical section by extrusion of a circular arc.');
% hold off
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if nargin < 1
    height = 1;
end
if nargin < 2
    radius = 1;
end
if nargin < 3
    center = [];
end
if nargin < 5
    sang = 0;
    eang = 2*pi;
end
surf = NURBSExtrude(NURBSCirc(radius,center,sang,eang),[0.0 0.0 height]);
%-----------------------------------------------------------------------------------------------------------------%
end