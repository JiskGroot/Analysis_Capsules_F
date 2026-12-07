clear all
monkey = 'monkeyN';
stim_dir = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\'];
logs_dir = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\',monkey,'\_logs\'];
filename = [logs_dir,'RANDTAB_shapes_',monkey,'.mat'];
makerand = 1;
nreps = 12;
arrays = [1,2,3,4];
gc_conditions = [2,4,6,8];
% arrays = [5];

load([stim_dir,'good_coords.mat']);

if exist(filename,'file') == 2
    load(filename);
    p = length(ALLMAT)+1;
else
    p = 1;
end

for array = arrays
    disp(['%%% %%% Array ',num2str(array)])
    name_array = ['array_',num2str(array)];
    for c = 1:length(gc_conditions)
        cones = gc_conditions(c);
        disp(['%%% Cone ',num2str(cones)])
        name_c = ['cones_',num2str(cones)];
        z = goods_coords(array,c);
        coords = all_coords.(name_array).(name_c){double(z)};
        for fg = 1:2
            for flip = 1:2
                if flip == 1
                    temp_s = coords.s;
                    if fg == 1
                        temp_t = coords.t_back;
                        temp_t2 = coords.t_fig;
                    else
                        temp_t = coords.t_fig;
                        temp_t2 = coords.t_back;
                    end
                else
                    temp_s = coords.s_flip;
                    if fg == 1
                        temp_t = coords.t_back_flip;
                        temp_t2 = coords.t_fig_flip;
                    else
                        temp_t = coords.t_fig_flip;
                        temp_t2 = coords.t_back_flip;
                    end
                end
                for col = 1:2
                    final = coords.stims{flip,col,fg};
                    imwrite(final,[stim_dir,'\',sprintf('%03.0f.bmp', p)]);
                    
                    ALLMAT(p,:) = [p array cones fg flip col];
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
save(filename,'ALLMAT','RANDTAB','ALLCOORDS','ALLMAT_reps','perm_idx');


