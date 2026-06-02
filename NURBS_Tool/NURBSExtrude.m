function srf = NURBSExtrude(curve,vector)
%% Definition of input and output parameters
%=================================================================================================================%
% NRBEXTRUDE: Construct a NURBS surface by extruding a NURBS curve, or construct
% a NURBS volume by extruding a NURBS surface.
%
% Calling Sequence:
%   srf = NURBSExtrude(crv,vec);
%
% INPUT:
%
%   crv		: NURBS curve or surface to extrude, see NURBSmak.
%   vec		: Vector along which the entity is extruded.
%
% OUTPUT:
%   srf		: NURBS surface or volume constructed.
%
% Description:
%
%   Constructs either a NURBS surface by extruding a NURBS curve along a
%   defined vector, or a NURBS volume by extruding a NURBS surface. In the
%   first case, the NURBS curve forms the U direction of the surface edge, and
%   is extruded along the vector in the V direction. In the second case, the
%   original surface forms the U and V direction of the volume, and is extruded
%   along the W direction.
%
% Examples:
%
% Example 1
%     crv = NURBStestCrv;
%      srf = NURBSExtrude(crv,[0 0 5]);
%      NURBSplot(srf,[40 10]);
%      title('Extrusion of a test curve along the z-axis');
%      hold off
%
% Example 2
%      crv1 = NURBSCirc(1, [0 0], 0, pi/2);
%      crv2 = NURBSCirc(2, [0 0], 0, pi/2);
%      srf  = NURBSRuled(crv1, crv2);
%      vol  = NURBSExtrude(srf, [0 0 1]);
%      NURBSplot(vol, [30 10 10])
%      title ('Extrusion of the quarter of a ring')
%
% Example 3
%      srf = NURBStestSurf;
%      vol = NURBSExtrude(srf, [0 0 10]);
%      NURBSplot(vol,[20 20 20]);
%      title('Extrusion of a test surface along the z-axis');
%      hold off
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (nargin < 2)
    error('Error too few input arguments!');
end

if (iscell (curve.knots))
    if (numel (curve.knots) == 3)
        error('Nurbs volumes cannot be extruded!');
    end
    for ii = 1:size(curve.coefs,3)
        coefs(:,:,ii) = vectrans(vector) * squeeze (curve.coefs(:,:,ii));
    end
    coefs = cat(4,curve.coefs,coefs);
    srf = NURBSmak(coefs,{curve.knots{:}, [0 0 1 1]});
else
    coefs = cat(3,curve.coefs,vectrans(vector)*curve.coefs);
    srf = NURBSmak(coefs,{curve.knots, [0 0 1 1]});
end
%-----------------------------------------------------------------------------------------------------------------%
end