function data=pCTdata()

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
%                     and
%                     https://www.mathworks.com/matlabcentral/fileexchange/view_license?file_info_id=35548
%
% Contact:            tigre.toolbox@gmail.com
% Codes:              https://github.com/CERN/TIGRE/
% Coded by:           Stefanie Kaser 
%--------------------------------------------------------------------------

% Load the pCT test data set (MATLAB/Plugins/pCT/data/pCT_data.mat), from
% wherever MATLAB's current folder is.
data_file=fullfile(fileparts(mfilename('fullpath')),'data','pCT_data.mat');
data=load(data_file);

end
