import numpy as np
import unittest

import lsst.utils.tests

from lsst.skymap.discreteSkyMap import DiscreteSkyMap
from helper import skyMapTestCase


# These are the PS1 Medium-Deep fields
coords = [(10.6750, 41.2667),  # M31
          (36.2074, -04.5833),  # XMM-LSS
          (53.1, -28.1333),  # CDFS
          (130.5917, +44.3167),  # IfA-Lynx
          (150.0, +02.2),  # COSMOS
          (161.9167, +58.0833),  # Lockman
          (185.0, +47.1167),  # NGC4258
          (213.7051, +53.0834),  # DEEP2-Field1/EGS
          (242.7875, +54.95),  # EliasN1
          (334.1875, +00.2833),  # SA22
          (352.3125, -00.4333),  # DEEP2-Field3
          (270.0, +66.56),  # North Ecliptic Pole
          ]
config = DiscreteSkyMap.ConfigClass()
config.raList = [c[0] for c in coords]
config.decList = [c[1] for c in coords]
config.radiusList = [2] * len(coords)


class DiscreteTestCase(skyMapTestCase.SkyMapTestCase):

    def setUp(self):
        self.setAttributes(
            SkyMapClass=DiscreteSkyMap,
            name="discrete",
            config=config,
            numTracts=len(coords),
            neighborAngularSeparation=None,  # don't test for fixed angular sep
            numNeighbors=None,  # ignored because neighborAngularSeparation is None
        )

    def testCompare(self):
        """Test that DiscreteSkyMap's extra state is included in its hash."""
        defaultSkyMap = self.getSkyMap()
        for index in (3, 5):
            config = self.getConfig()
            # delete one tract
            del config.raList[index]
            del config.decList[index]
            del config.radiusList[index]
            skyMap = self.getSkyMap(config=config)
            self.assertNotEqual(skyMap, defaultSkyMap)
        for radius in (1.8, 2.3):
            config = self.getConfig()
            config.radiusList[5] = radius
            skyMap = self.getSkyMap(config=config)
            self.assertNotEqual(skyMap, defaultSkyMap)
        for ra in (35.1, 72.6):
            config = self.getConfig()
            config.raList[5] = ra
            skyMap = self.getSkyMap(config=config)
            self.assertNotEqual(skyMap, defaultSkyMap)
        for dec in (-5.2, 1.8):
            config = self.getConfig()
            config.decList[5] = dec
            skyMap = self.getSkyMap(config=config)
            self.assertNotEqual(skyMap, defaultSkyMap)

    def testDifferentSizes(self):
        """Test that the patches of a tract do not depend on which other tracts
        have been used, if the tracts have different numbers of patches.
        """
        config = self.getConfig()
        config.raList = [10.0, 40.0, 70.0]
        config.decList = [0.0, 0.0, 0.0]
        config.radiusList = [1.0, 2.5, 1.5]

        def getPatches(skyMap, index):
            tract = skyMap[index]
            nx, ny = tract.getNumPatches()
            pairs = [(x, y) for y in range(ny) for x in range(nx)]
            patches = [tract.getPatchInfo(pair) for pair in pairs]
            self.assertEqual([patch.sequential_index for patch in patches], list(range(nx*ny)))
            self.assertEqual([tract[i].index for i in range(nx*ny)], pairs)
            return [(patch.index, patch.inner_bbox, patch.outer_bbox) for patch in patches]

        alone = [getPatches(self.getSkyMap(config=config), index) for index in range(3)]
        self.assertEqual(len({len(patches) for patches in alone}), 3)
        skyMap = self.getSkyMap(config=config)
        for tract in skyMap:
            self.assertIsNotNone(tract)
        for index in range(3):
            self.assertEqual(getPatches(skyMap, index), alone[index])

    def testFindTractIdPatchIdArray(self):
        np.random.seed(12345)

        skymap = self.getSkyMap()

        ras = np.random.uniform(low=0.0, high=360.0, size=1000)
        decs = np.random.uniform(low=-90.0, high=90.0, size=1000)

        # Make sure we have points just off a tract, on its edge, just inside
        # it, and on either side of a patch boundary.  Integer pixel i covers
        # pixel positions [i - 0.5, i + 0.5).
        tract = skymap[0]
        wcs = tract.wcs
        xPatchEdge = tract.patch_inner_dimensions[0] - 0.5
        ras2, decs2 = wcs.pixelToSkyArray(
            [-0.75, -0.5, -0.25, 10.0, 10.0, xPatchEdge - 0.25, xPatchEdge + 0.25],
            [10.0, 10.0, 10.0, -0.5, -0.25, 10.0, 10.0],
            degrees=True,
        )
        ras = np.concatenate((ras, ras2))
        decs = np.concatenate((decs, decs2))

        coords = [lsst.geom.SpherePoint(ra*lsst.geom.degrees, dec*lsst.geom.degrees)
                  for ra, dec in zip(ras, decs)]

        tractIds = [skymap.findTract(coord).getId() for coord in coords]
        patchIds = np.zeros(len(tractIds), dtype=np.int32)
        for i, tractId in enumerate(tractIds):
            tract = skymap[tractId]
            try:
                patch = tract.findPatch(coords[i])
                index = patch.sequential_index
            except LookupError:
                # Not in a tract at all.
                tractIds[i] = -1
                index = -1
            patchIds[i] = index

        tractIds2, patchIds2 = skymap.findTractIdPatchIdArray(ras, decs, degrees=True)

        np.testing.assert_array_equal(tractIds2, tractIds)
        np.testing.assert_array_equal(patchIds2, patchIds)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
