function test_commonGeometry()
% The geometry helpers build the scans they describe: every view is read back with from_TIGRE_to_vector
% (tested in test_vectorGeometry) and compared with what the helper's help text promises. Needs no GPU.
% The same checks as Python's test_common_geometry.py.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'Utilities'));
tol=1e-9;

%% staticDetLinearSourceGeo: the source moves along its line, the detector stays put
geo=smallGeo();
s=linspace(-120,120,9);
[g,a]=staticDetLinearSourceGeo(geo,s,20,30);
vec=from_TIGRE_to_vector(g,a);
central=from_TIGRE_to_vector(geo,[0;0;0]);
R=rz(30*pi/180);
source=central(1:3).'+[s*sind(20); s*cosd(20); 0*s];
assertClose(vec(:,1:3),(R*source).',tol,'linear source: source');
for k=[4 7 10]
    assertClose(vec(:,k:k+2),repmat((R*central(k:k+2).').',9,1),tol,'linear source: detector');
end

%% ArbitrarySourceDetMoveGeo: sources around the object, detector facing the origin
t=linspace(0,2*pi,9); t=t(1:8);
src=[300*cos(t); 300*sin(t); linspace(-30,30,8)];
det=-src*200/300;
geo=smallGeo();
geo.offOrigin=[4;-3;2];
[g,a]=ArbitrarySourceDetMoveGeo(geo,src,det);
vec=from_TIGRE_to_vector(g,a);
assertClose(vec(:,1:3),(src-geo.offOrigin).',tol,'arbitrary: source');
assertClose(vec(:,4:6),(det-geo.offOrigin).',tol,'arbitrary: detector centre');
normal=cross(vec(:,7:9),vec(:,10:12),2);
normal=normal./sqrt(sum(normal.^2,2));
assertClose(normal,(-det./sqrt(sum(det.^2,1))).',tol,'arbitrary: detector faces the origin');
assertClose(vec(:,9),zeros(8,1),tol,'arbitrary: detector rows stay horizontal');

%% ArbitrarySourceDetMoveGeo: d_rot is added to rotDetector
d_rot=[4;-6;10];
[g,a]=ArbitrarySourceDetMoveGeo(smallGeo(),[300;0;0],[],d_rot);
expected=smallGeo();
expected.rotDetector=d_rot*pi/180;
assertClose(from_TIGRE_to_vector(g,a),from_TIGRE_to_vector(expected,[0;0;0]),tol,'arbitrary: d_rot');

%% ArbitrarySourceDetectorFixedObject reproduces the vectors it is given
geo=smallGeo();
geo.offDetector=[-6;4];
geo.rotDetector=[0.05;-0.1;0.2];
vec=from_TIGRE_to_vector(geo,[pi 0 1 2.5 4]); % pi: the source on the -x axis
[g,a]=ArbitrarySourceDetectorFixedObject(smallGeo(),vec(:,1:3).',vec(:,4:6).',vec(:,7:9).',vec(:,10:12).','use_center_correction',false);
assertClose(from_TIGRE_to_vector(g,a),vec,1e-8,'fixed object');

fprintf('PASS common geometry helpers: linear source, arbitrary source and detector, fixed object\n');
end

function geo=smallGeo()
geo=defaultGeometry('nVoxel',[32;32;32]);
geo.DSO=300;
geo.DSD=500;
end

function R=rz(a)
R=[cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
end

function assertClose(actual,expected,tol,what)
assert(isequal(size(actual),size(expected)),'%s: size %s, expected %s',what,mat2str(size(actual)),mat2str(size(expected)));
err=max(abs(actual(:)-expected(:)));
assert(err<=tol,'%s: max error %g > %g',what,err,tol);
end
