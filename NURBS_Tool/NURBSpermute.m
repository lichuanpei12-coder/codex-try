function tvol = NURBSpermute(vol, ord)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSpermute: Rearrange the directions of a NURBS volume or surface.
% 
% Calling Sequence:
%   tvol = NURBSpermute(vol,order)
%
% INPUT:
%   vol		: NURBS volume or surface, see NURBSmak.
%   order   : the order to rearrange the directions of the NURBS entity.
%
% OUTPUT:
%   tvol	: NURBS volume or surface with rearranged directions.
% 
% Description:
% 
%   Utility function that rearranges the directions of a NURBS volume or
%   surface. For surfaces, nrbpermute(srf,[2 1]) is the same as
%   nrbtransp(srf). NURBS curves cannot be rearranged.
%
% demo
% vol = NURBSRevolve(NURBS4surf([1 0], [2 0], [1 1], [2 1]), [0 0 0], [0 1 0], pi/8);
% NURBSplot(vol,[5 10 20]);
% title('NURBS volume and the same after reordering the directions')
% hold on
% vol.coefs(1,:,:) = vol.coefs(1,:,:) + 2;
% vol = NURBSpermute(vol,[2 3 1]);
% NURBSplot(vol,[5 10 20]);
% hold off
%
% demo
% vol = NURBSRevolve (NURBS4surf ([1 0], [2 0], [1 1], [2 1]), [0 0 0], [0 1 0], pi/8);
% perm1 = [1 3 2];
% perm2 = [2 1 3];
% vol2 = NURBSpermute (vol, perm1);
% vol3 = NURBSpermute (vol, perm2);
% assert (vol.number(perm1), vol2.number)
% assert (vol.order(perm1), vol2.order)
% assert ({vol.knots{perm1}}, vol2.knots)
% assert (permute(vol.coefs, [1, perm1+1]), vol2.coefs)
% assert (vol.number(perm2), vol3.number)
% assert (vol.order(perm2), vol3.order)
% assert ({vol.knots{perm2}}, vol3.knots)
% assert (permute(vol.coefs, [1, perm2+1]), vol3.coefs)
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (~iscell(vol.knots))
  error('A NURBS curve cannot be rearranged.');
end
tvol = NURBSmak (permute (vol.coefs, [1, ord+1]), {vol.knots{ord}});
%-----------------------------------------------------------------------------------------------------------------%
end