function h=plotgeometry(geo,angles,varargin)
%PLOTGEOMETRY draws the scanner geometry in 3D, to scale: the image, the
% source and the detector.
%
%   PLOTGEOMETRY(GEO) draws GEO at angle 0.
%   PLOTGEOMETRY(GEO,ANGLES) draws the scan with angles ANGLES, 1xN or 3xN
%   radians, as for Ax.
%   h=PLOTGEOMETRY(...) returns the figure handle.
%
%   The positions come from FROM_TIGRE_TO_VECTOR, the same model of the
%   geometry that the projectors use, so any TIGRE cone-beam geometry is
%   drawn as it is: offsets, detector rotations, the three angles, values
%   that change from view to view, and trajectories that are not a circle.
%   One view is drawn in full (the source, the cone of rays and the
%   detector). The rest of the scan is drawn faintly: the paths of the
%   source and of the detector centre, outlines of the detector at a few
%   views along the scan, and the shadow of both paths on the floor.
%
%   PLOTGEOMETRY(GEO,ANGLES,OPTS,VAL,...) with options:
%   'View':       index of the view drawn in full. Default 1.
%   'Trajectory': number of views along the scan where a faint outline of
%                 the detector is drawn. 0 draws none. Default 12.
%   'Animate':    true steps the full view through all the views, on
%                 screen. Nothing is saved. Default false.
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
% Coded by:           Ander Biguri
%--------------------------------------------------------------------------
if nargin<2 || isempty(angles)
    angles=0;
end
[iview,trajectory,animate]=parse_inputs(varargin{:});

vectors=from_TIGRE_to_vector(geo,angles);
nViews=size(vectors,1);
if iview<1 || iview>nViews
    error('TIGRE:plotgeometry:InvalidInput','View must be between 1 and %d',nViews);
end
nU=double(geo.nDetector(1));
nV=double(geo.nDetector(2));

% the image box, and everything drawn, to set the limits
half=double(geo.sVoxel(:)).'/2;
[bx,by,bz]=ndgrid([-1 1],[-1 1],[-1 1]);
box=[bx(:) by(:) bz(:)].*half;
corners=zeros(4*nViews,3);
for k=1:nViews
    corners(4*k-3:4*k,:)=detectorCorners(vectors(k,:),nU,nV);
end
every=[box; vectors(:,1:3); corners];
low=min(every,[],1);
high=max(every,[],1);
% x and y always get the same span, so a circle looks round; z is to scale
middle=(low(1:2)+high(1:2))/2;
span=max(high(1:2)-low(1:2));
low(1:2)=middle-span/2;
high(1:2)=middle+span/2;
floorZ=low(3)-0.05*(high(3)-low(3)+1e-9);
low(3)=floorZ;

h=figure('Name','TIGRE geometry','Color',[1 1 1]);
hold on
xlabel('x'); ylabel('y'); zlabel('z');
title(sprintf('TIGRE geometry, to scale: view %d of %d',iview,nViews));

% the image
for i=1:8
    for j=i+1:8
        if sum(box(i,:)~=box(j,:))==1
            plot3(box([i j],1),box([i j],2),box([i j],3),'Color',[0.35 0.35 0.35]);
        end
    end
end
axisLength=0.6*min(half);
quiver3(0,0,0,axisLength,0,0,0,'r','LineWidth',1.2);
quiver3(0,0,0,0,axisLength,0,0,'g','LineWidth',1.2);
quiver3(0,0,0,0,0,axisLength,0,'b','LineWidth',1.2);

% the rest of the scan, faintly
orange=[0.95 0.5 0.1];
if nViews>1
    plot3(vectors(:,1),vectors(:,2),vectors(:,3),'Color',orange,'LineWidth',1);
    plot3(vectors(:,4),vectors(:,5),vectors(:,6),'--','Color',[0.45 0.45 0.45]);
    plot3(vectors(:,1),vectors(:,2),floorZ*ones(nViews,1),'Color',[0.75 0.75 0.75]);
    plot3(vectors(:,4),vectors(:,5),floorZ*ones(nViews,1),'Color',[0.75 0.75 0.75]);
    if trajectory>0
        for k=unique(round(linspace(1,nViews,min(trajectory,nViews))))
            c=detectorCorners(vectors(k,:),nU,nV);
            patch(c(:,1),c(:,2),c(:,3),'w','FaceColor','none','EdgeColor',[0.7 0.7 0.7]);
        end
    end
end

% the view drawn in full
c=detectorCorners(vectors(iview,:),nU,nV);
panel=patch(c(:,1),c(:,2),c(:,3),[0.12 0.47 0.71],'FaceAlpha',0.35,'EdgeColor',[0.2 0.2 0.2]);
s=vectors(iview,1:3);
sourceDot=plot3(s(1),s(2),s(3),'.','Color',orange,'MarkerSize',25);
rays=zeros(4,1);
for r=1:4
    rays(r)=plot3([s(1) c(r,1)],[s(2) c(r,2)],[s(3) c(r,3)],'Color',orange,'LineWidth',0.5);
end
central=plot3(vectors(iview,[1 4]),vectors(iview,[2 5]),vectors(iview,[3 6]),':','Color',[0.3 0.3 0.3]);

axis equal
axis([low(1) high(1) low(2) high(2) low(3) high(3)]);
grid off
set(gca,'Color','none');
view([-60 25]);

if animate && nViews>1
    for k=1:nViews
        if ~ishandle(h)
            break
        end
        c=detectorCorners(vectors(k,:),nU,nV);
        s=vectors(k,1:3);
        set(panel,'XData',c(:,1),'YData',c(:,2),'ZData',c(:,3));
        set(sourceDot,'XData',s(1),'YData',s(2),'ZData',s(3));
        for r=1:4
            set(rays(r),'XData',[s(1) c(r,1)],'YData',[s(2) c(r,2)],'ZData',[s(3) c(r,3)]);
        end
        set(central,'XData',vectors(k,[1 4]),'YData',vectors(k,[2 5]),'ZData',vectors(k,[3 6]));
        title(sprintf('TIGRE geometry, to scale: view %d of %d',k,nViews));
        drawnow
        pause(0.05);
    end
    pause(1); % hold the last view, so the end is clear
end
end

function c=detectorCorners(vec,nU,nV)
d=vec(4:6); u=vec(7:9); v=vec(10:12);
c=[d-nU/2*u-nV/2*v; d+nU/2*u-nV/2*v; d+nU/2*u+nV/2*v; d-nU/2*u+nV/2*v];
end

function [iview,trajectory,animate]=parse_inputs(varargin)
opts={'view','trajectory','animate'};
if mod(nargin,2)
    error('TIGRE:plotgeometry:InvalidInput','Options come in name, value pairs');
end
iview=1;
trajectory=12;
animate=false;
for ii=1:2:nargin
    opt=lower(varargin{ii});
    val=varargin{ii+1};
    switch opt
        case 'view'
            iview=val;
        case 'trajectory'
            trajectory=val;
        case 'animate'
            animate=logical(val);
        otherwise
            error('TIGRE:plotgeometry:InvalidInput','Optional parameter "%s" does not exist. Options: %s',opt,strjoin(opts,', '));
    end
end
end
