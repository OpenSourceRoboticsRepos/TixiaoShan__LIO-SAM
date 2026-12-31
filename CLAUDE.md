# LIO-SAM

Tightly-coupled lidar-inertial odometry by smoothing and mapping (IROS 2020, doi 10.1109/IROS45743.2020.9341176).
ROS 1 catkin package `lio_sam`; branch `ros2` holds the ROS 2 version.

## Build and run

```bash
catkin_make                          # ROS Kinetic or Melodic, GTSAM 4.0 from ppa:borglab/gtsam-release-4.0
roslaunch lio_sam run.launch         # the four nodes, robot_state_publisher, navsat/EKF and RViz
rosbag play <bag> -r 3               # -r 1 with GPS or loop closure
```

There are no tests and no evaluation scripts. Noetic needs small source changes (upstream issue 206).

## Architecture

- `src/imageProjection.cpp`: range image and deskewing with the IMU. Input clouds need `ring` and `time` fields.
- `src/featureExtraction.cpp`: edge and planar features by curvature.
- `src/mapOptmization.cpp`: scan-to-map matching and the global factor graph (odometry, GPS, loop closure; iSAM2).
  A scan is mapped only if it is at least `mappingProcessInterval` (0.15 s) after the last one: every second scan at 10 Hz.
- `src/imuPreintegration.cpp`: second graph, for IMU bias and odometry at IMU rate. It resets itself
  ("reset IMU-preintegration") when speed or bias are not plausible.
- `include/utility.h`: all parameters, read from `config/params.yaml`. A 9-axis IMU is required.
- GPS factors are off by default: `gpsTopic` is `odometry/gpsz`; set `odometry/gps` to use them.
- `launch/include/module_navsat.launch`: `robot_localization` converts `/gps/fix` to `odometry/gps`.

## Docker (replication)

The `Dockerfile` in the root builds the package on Kinetic and is not changed. The demo is a layer on top of it:

```bash
docker build -t liosam-kinetic-xenial .
docker build -f docker/Dockerfile.demo -t lio-sam:demo docker
docker run --rm --cpus=3 -v <data>:/data:ro -v <out>:/out lio-sam:demo
```

- `docker/demo/run_demo.sh`: headless runs of LIO-odom, LIO-GPS and LIO-SAM (`CONFIGS`, `REPEATS`, `RATE`, `BAG`, `SETTINGS`, `GT`).
- `docker/demo/recorder.py`, `evaluate.py`: trajectories, mapping time, RMSE against GPS, end-to-end error, PASS/FAIL.
- `docker/demo/campus_small_ends.txt`: reference pose of the last scans relative to the first one, made with
  `dump_ends.py` and `register_ends.py` (scan registration, no LIO-SAM).
- `docker/demo/campus.yaml`, `m2dgr.yaml`: settings for the campus bags and for M2DGR.
