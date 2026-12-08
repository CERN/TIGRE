function test_OS_SART_sinogram_mask()
% Run on a small cone-beam scan to check exclusion and the reported norm.
geo=defaultGeometry('nVoxel',[16;16;12]);
geo.nDetector=[24;20];
geo.dDetector=geo.sDetector./geo.nDetector;
angles=(0:7)*2*pi/8;
phantom=zeros(geo.nVoxel','single');
phantom(5:12,5:12,4:9)=0.02;
proj=Ax(phantom,geo,angles);
valid=true(size(proj));
valid(:,9:10,:)=false;
valid(:,13,1:2:end)=false;
corrupt=proj;
corrupt(~valid)=NaN;
opts={'BlockSize',3,'Verbose',0,'OrderStrategy','ordered','sinogram_mask',valid, ...
      'redundancy_weighting',false};
[x,err]=OS_SART(corrupt,geo,angles,1,opts{:});
expected=OS_SART(proj,geo,angles,1,opts{:});
assert(all(isfinite(x(:))) && any(x(:)>0));
assert(norm(x(:)-expected(:)) <= 1e-5 * norm(expected(:)));
predicted=Ax(x,geo,angles,'Siddon');
expected_err=norm(proj(valid)-predicted(valid));
assert(abs(err(1)-expected_err) <= 1e-5 * max(1,expected_err));
end
