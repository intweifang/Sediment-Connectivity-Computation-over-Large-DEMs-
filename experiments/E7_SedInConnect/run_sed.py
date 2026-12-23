# -*- coding: utf-8 -*-
import os
import pathlib, time
import sedinconnect as sic
W=pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT/"返修"/"本轮执行")).expanduser().resolve()/"E7_SedInConnect"
out=W/"outputs"; out.mkdir(exist_ok=True)
t0=time.time()
p=sic.compute_ic(
    dtm=W/"inputs"/"dem_small_30m.tif",
    target=W/"inputs"/"target_small.shp",
    output=out/"ic_sed_small.tif",
    cell_size=30.0,
    custom_weight=W/"inputs"/"weight_small.tif",
    auto_weight=False,
    fill_dtm=False,
    save_components=True,
    n_workers=4,
    chunk_size=1024,
    save_run_log=False,
    log_func=print,
)
print("DONE",p,"elapsed",round(time.time()-t0,1))
