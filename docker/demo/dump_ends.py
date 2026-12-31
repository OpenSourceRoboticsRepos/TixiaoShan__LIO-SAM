"""Dump the first and last scans of a bag and all gyro data to npz (runs in a ROS container)."""
import sys
import numpy as np, rosbag
import sensor_msgs.point_cloud2 as pc2
bag, topic, imut, out, n1, n2 = sys.argv[1:7]
n1, n2 = int(n1), int(n2)
b = rosbag.Bag(bag); N = b.get_message_count(topic)
d = {}; st = []
for i, (_, m, _) in enumerate(b.read_messages(topics=[topic])):
    st.append(m.header.stamp.to_sec())
    if i < n1 or i >= N - n2:
        d['s%d' % i] = np.array(list(pc2.read_points(m, ('x', 'y', 'z', 'time', 'ring'), skip_nans=True)), dtype=np.float32)
g = [(m.header.stamp.to_sec(), m.angular_velocity.x, m.angular_velocity.y, m.angular_velocity.z,
      m.orientation.x, m.orientation.y, m.orientation.z, m.orientation.w) for _, m, _ in b.read_messages(topics=[imut])]
np.savez_compressed(out, stamps=np.array(st), imu=np.array(g), **d)
print(N, len(d), len(g))
