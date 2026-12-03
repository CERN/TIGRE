function test_pCT_plugin()
% Proton CT plugin (Compile pCT): 100 straight protons through the centres
% of a 4x4 optimised radiography, no hull. Each pixel is the mean WEPL of
% its protons, so pixel (iy,ix) must be 10+ix+4*iy. Fewer than 256 protons
% used to fail to launch the kernel. Same as Python's test_pct_plugin.py.
% Needs a GPU and Compile pCT; skipped if the plugin is not compiled, like the
% Python test.
if exist('pCTCubicSpline_mex','file')~=3
    fprintf('SKIP pCT plugin: not compiled (Compile pCT)\n');
    return
end
geo.dDetector=[0.5; 0.5];
geo.sDetector=[2; 2];
geo.DSID=245;
geo.DSO=300;
geo.DSD=355;
geo.hull=[0; 0; 0; 0];
geo.mode='parallel';

n=100;
k=(0:n-1)';
ix=mod(mod(k,16),4);          % pixel column, 0..3
iy=floor(mod(k,16)/4);        % pixel row, 0..3
x=(ix+0.5-2)*geo.dDetector(1);
y=(iy+0.5-2)*geo.dDetector(2);
pos=single([x; y]);           % all x, then all y
dir=zeros(2*n,1,'single');    % straight along z
wepl=10+ix+4*iy;              % double: pCTCubicSpline converts

proj=pCTCubicSpline(pos, pos, dir, dir, wepl, 100, geo);

[IX,IY]=meshgrid(0:3,0:3);
expected=single(10+IX+4*IY);
assert(isequal(size(proj),[4 4]),'pCT radiography should be 4x4');
assert(max(abs(proj(:)-expected(:)))<1e-4,'pCT radiography should be the mean WEPL per pixel');
fprintf('PASS pCT plugin: straight protons give the mean WEPL per pixel\n');
end
