clear all
monkey = 'monkeyN';
stim_dir = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\Natural\'];
logs_dir = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\',monkey,'\_logs\'];
stim_type_dir = 'Pics_gray_mag_renamed\';
filename = [logs_dir,'RANDTAB_natural_',monkey,'.mat'];
makerand = 1;
nreps = 48;

temp_filename = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\_temps\TEMP_shapes+lines_ok.mat'];
load(temp_filename,'all_coords');
gc_conditions = [2,4,6,8];
arrays = [2,3,4,5,8,9,10,101];

p = 1;
for array = arrays
    disp(['%%% %%% Array ',num2str(array)])
    name_array = ['array_',num2str(array)];
    for c = 1:length(gc_conditions)
        cones = gc_conditions(c);
        disp(['%%% Cone ',num2str(cones)])
        name_c = ['cones_',num2str(cones)];
        if isfield(all_coords.(name_array),name_c)
            coords = all_coords.(name_array).(name_c){1};
            class = coords.idx_fig;
            temp_path = [stim_dir,stim_type_dir,'array',mat2str(array),'_gc',mat2str(cones),'.png'];
            final = imread(temp_path);
            for fg = 1:2
                temp_s = coords.s;
                if fg == 1
                    temp_t = coords.t_back;
                    temp_t2 = coords.t_fig;
                else
                    temp_t = coords.t_fig;
                    temp_t2 = coords.t_back;
                end
                imwrite(final,[stim_dir,'\',sprintf('%03.0f.bmp', p)]);
                
                ALLMAT(p,:) = [p array cones fg class];
                name_p = ['stim_',num2str(p)];
                ALLCOORDS.(name_p).s = temp_s;
                ALLCOORDS.(name_p).t_fig = temp_t;
                ALLCOORDS.(name_p).t_back = temp_t2;
                pause(1)
                p = p+1;
            end
        end
    end
end

ALLMAT_reps = [];
for i = 1:nreps
    ALLMAT_reps = [ALLMAT_reps; ALLMAT];
end
if makerand
    
    perm_idx = randperm(length(ALLMAT_reps),length(ALLMAT_reps));
    RANDTAB = ALLMAT_reps(perm_idx,:);
else
    RANDTAB = ALLMAT_reps;
end
% save(filename,'ALLMAT','RANDTAB','ALLCOORDS','ALLMAT_reps','perm_idx');


