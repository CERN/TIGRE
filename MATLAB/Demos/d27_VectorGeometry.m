%% DEMO 27: Three ways to describe a scan: TIGRE's geo, vectors and RTK
%
%
%
% The same cone-beam scan can be written down in different ways. TIGRE
% converts between three of them:
%
% 1. TIGRE's own geometry: geo.DSO, geo.DSD, the angles, and the offsets and
%    rotations of the detector and the image (geo.offDetector,
%    geo.rotDetector, geo.offOrigin, geo.COR).
% 2. Vectors: per view, 12 numbers giving positions instead of angles:
%      vectors(i, 1:3)    s, the position of the source
%      vectors(i, 4:6)    d, the centre of the detector
%      vectors(i, 7:9)    u, the step from one pixel to the next column
%      vectors(i, 10:12)  v, the step from one row to the next
%    in TIGRE's world frame: the image does not move, its centre is at the
%    origin, and everything is in the units of geo (mm). This is the layout
%    of ASTRA's "cone_vec" geometry, but the axes, units and data order are
%    TIGRE's. from_TIGRE_to_vector / from_vector_to_TIGRE.
% 3. RTK's geometry (the Reconstruction Toolkit, openrtk.org): per view,
%    the gantry, out-of-plane and in-plane angles, the source and detector
%    offsets, and two distances, as in RTK's geometry.xml.
%    tigre_geo_to_rtk_geo / rtk_geo_to_tigre_geo.
%
% The user guide has a figure of each, for the view of part 1:
% https://cern.github.io/TIGRE/user-guide/geometry.html
%
% Does your scanner or software describe its geometry another way? Please
% tell us: open an issue at https://github.com/CERN/TIGRE/issues with the
% definition (a document or a paper) and, if you can, one example scan, and
% we will add a conversion to TIGRE.
%
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
% This file is part of the TIGRE Toolbox
%
% Copyright (c) 2015, University of Bath and
%                     CERN-European Organization for Nuclear Research
%                     All rights reserved.
%
% License:            Open Source under BSD.
%                     See the full license at
%                     https://github.com/CERN/TIGRE/blob/master/LICENSE
%
% Contact:            tigre.toolbox@gmail.com
% Codes:              https://github.com/CERN/TIGRE/
%--------------------------------------------------------------------------
%% Initialize
clear;
close all;

%% 1. One view, three descriptions
% The view in the user guide's figures: a small schematic scanner, with the
% source at 36.87 degrees and the detector shifted by 10 mm along u and 6 mm
% along v.
geo=defaultGeometry('nVoxel',[128;128;128]);
geo.DSO=60;
geo.DSD=100;
geo.nDetector=[5;4];
geo.dDetector=[12;12];
geo.sDetector=geo.nDetector.*geo.dDetector;
geo.offDetector=[10;6];                     % (u; v)
angles=atan2(3,4);

fprintf('TIGRE:   DSO = %g  DSD = %g  angles = %.4f  offDetector = [%g; %g]\n', ...
        geo.DSO,geo.DSD,angles,geo.offDetector);

vectors=from_TIGRE_to_vector(geo,angles);
fprintf('Vectors: s = [%g %g %g]  d = [%g %g %g]  u = [%g %g %g]  v = [%g %g %g]\n',vectors(1,:));

[rtk,detectorOrigin]=tigre_geo_to_rtk_geo(geo,angles);
disp('RTK:'); disp(rtk);
fprintf('first pixel (the projections'' MetaImage Offset): [%g; %g]\n',detectorOrigin);

%% 2. And back: each description gives the same scan
[geoV,anglesV]=from_vector_to_TIGRE(geo,vectors);
[geoR,anglesR]=rtk_geo_to_tigre_geo(rtk,geo.nDetector,geo.dDetector,detectorOrigin);
fprintf('From vectors, largest difference: %g mm\n', ...
        max(max(abs(from_TIGRE_to_vector(geoV,anglesV)-vectors))));
fprintf('From RTK, largest difference:     %g mm\n', ...
        max(max(abs(from_TIGRE_to_vector(geoR,anglesR)-vectors))));

%% 3. A scan given as vectors: a saddle trajectory
% The source goes round at distance DSO from the axis, at height
% 150*cos(2*alpha), going up and down twice per turn. In every view the
% central ray goes through the centre of the image, and the detector faces
% the source at distance DSD, with its rows horizontal.
geo=defaultGeometry('nVoxel',[128;128;128]);
nViews=360;
alpha=linspace(0,2*pi,nViews+1); alpha=alpha(1:end-1).';
height=150; % mm

source=[geo.DSO*cos(alpha), geo.DSO*sin(alpha), height*cos(2*alpha)];
ray=-source./sqrt(sum(source.^2,2));        % unit vectors, source -> image centre
centre=source+geo.DSD*ray;
u=cross(ray,repmat([0 0 1],nViews,1),2);
u=u./sqrt(sum(u.^2,2));
v=cross(u,ray,2);
vectors=[source, centre, geo.dDetector(1)*u, geo.dDetector(2)*v];

% TIGRE's geometry of the same scan: per-view DSO, DSD, offDetector,
% rotDetector, and three Euler angles per view.
[geoSaddle,anglesSaddle]=from_vector_to_TIGRE(geo,vectors);
% In RTK, the tilt of the source is an out-of-plane angle
rtk=tigre_geo_to_rtk_geo(geoSaddle,anglesSaddle);
fprintf('Saddle, RTK''s OutOfPlaneAngle from %.2f to %.2f degrees\n', ...
        min(rtk.OutOfPlaneAngle),max(rtk.OutOfPlaneAngle));

% See the trajectory: the whole scan faintly, view 46 in full.
% 'Animate', true steps through the views.
plotgeometry(geoSaddle,anglesSaddle,'View',46);

%% Simulate and reconstruct
head=headPhantom(geo.nVoxel);
projections=Ax(head,geoSaddle,anglesSaddle);
plotProj(projections,anglesSaddle(1,:));

% FDK needs a circular scan, so use an iterative algorithm.
img=CGLS(projections,geoSaddle,anglesSaddle,20);
plotImg([head img],'Dim','x');
