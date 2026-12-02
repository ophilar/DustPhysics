"""Read-only native CARLA world snapshot for external dust coupling.

The scenario runner owns simulation time and actors. This observer never
ticks, spawns or mutates the simulator. Poses are actor-local to world,
both in right-handed forward/left/up coordinates, in metres. This captures
geometry kinematics, not radiance, emission rates or optical measurements.
"""
import argparse
import json
from math import isfinite
from pathlib import Path


def right_handed_pose(transform):
    """Convert the native actor-to-world matrix into the declared right-handed basis."""
    matrix = transform.get_matrix()
    signs = (1, -1, 1, 1)
    return [[signs[i] * matrix[i][j] * signs[j] for j in range(4)] for i in range(4)]


def snapshot_record(snapshot, actor_ids):
    ids = tuple(actor_ids)
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Require nonempty distinct actor IDs")
    records = []
    for actor_id in ids:
        actor = snapshot.find(actor_id)
        if actor is None:
            raise ValueError(f"Actor {actor_id} absent from frame {snapshot.frame}")
        velocity = actor.get_velocity()
        records.append({
            "actor_id": actor_id,
            "world_from_actor": right_handed_pose(actor.get_transform()),
            "world_linear_velocity_m_s": [velocity.x, -velocity.y, velocity.z],
        })
    return {"frame": snapshot.frame,
            "simulation_time_s": snapshot.timestamp.elapsed_seconds,
            "coordinate_convention": "right-handed x-forward y-left z-up",
            "actors": records}


def capture(host, port, timeout_s, actor_ids, output):
    import carla
    if not isfinite(timeout_s) or timeout_s <= 0:
        raise ValueError("Require finite positive timeout")
    client = carla.Client(host, port)
    client.set_timeout(timeout_s)
    client_version = client.get_client_version()
    server_version = client.get_server_version()
    if client_version != server_version:
        raise RuntimeError(f"CARLA version mismatch: {client_version} != {server_version}")
    world = client.get_world()
    record = snapshot_record(world.get_snapshot(), actor_ids)
    record.update({"carla_version": server_version,
                   "map": world.get_map().name,
                   "scope": "actor snapshot only; no sensor frame or dust transport"})
    with Path(output).open("x") as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", required=True)
    parser.add_argument("--port", required=True, type=int)
    parser.add_argument("--timeout-s", required=True, type=float)
    parser.add_argument("--actor-id", required=True, type=int, nargs="+")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    capture(args.host, args.port, args.timeout_s, args.actor_id, args.output)
