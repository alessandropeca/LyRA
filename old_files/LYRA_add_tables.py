
def LYRA_add_tables(args):
    globals().update(args)
    global add_tables
    
    import numpy as np

    exit_err = np.sqrt(ra_output_err**2 + dec_output_err**2)
    
    data_to_write = {"OutID": ID_output,
                    "RAout": ra_output,
                    "DECout": dec_output,
                    "match_err": exit_err,
                    "r": -99,
                    "C_flag": 0
                    }
    
    df = pd.DataFrame(data_to_write)
    df = df.sort_values(by=["OutID"])
    print('Writing outputs...')
    out_file_name = path_output+filename_LR+".csv"
    df.to_csv(out_file_name, sep=',', index=False, header=True)
    print('... done.\n')