#!/usr/bin/env python3

# 
# This installs the module Stievano2026a and its dependencies.
# The exact revisions used are listed in the table below.
# However, note that this script may also apply further patches.
# If so, all patches are required to be the current folder, or,
# in the one that you specified as argument to this script.
# 
# 
# |      module name      |      branch name      |                 commit sha                 |         commit date         |
# |-----------------------|-----------------------|--------------------------------------------|-----------------------------|
# |      dune-alugrid     |  origin/releases/2.9  |  ce66ce4d260ba371d730e38cff33eb27d4a19507  |  2023-11-01 14:12:28 +0000  |
# |       dune-istl       |  origin/releases/2.9  |  1582b9e200ad098d0f00de2c135f9eed38508319  |  2023-10-19 09:15:16 +0000  |
# |       dune-grid       |  origin/releases/2.9  |  75b66b0ebf0656e21af08798188b3d2848c9574d  |  2023-12-16 13:50:39 +0000  |
# |         dumux         |  origin/releases/3.8  |  c8f61c1f81ca511415c656e834cc0ded17572025  |  2023-12-01 10:12:26 +0000  |
# |  dune-localfunctions  |  origin/releases/2.9  |  f2c7cfb96327fbfd29744dccf5eac015a1dfa06f  |  2023-12-16 13:51:43 +0000  |
# |     Stievano2026a     |      origin/main      |  da1ce776e88bcffb7c282d7928710d5165fecca5  |  2026-11-26 14:28:40 +0100  |
# |     dune-geometry     |  origin/releases/2.9  |  7d5b1d81ad997f81637ac97f753f80a64ff9cdb0  |  2023-12-16 13:50:03 +0000  |
# |     dune-foamgrid     |  origin/releases/2.9  |  2bf9fe68e6ccaa389adbdbdeff41557b99ed0375  |  2023-07-20 23:55:46 +0000  |
# |      dune-common      |  origin/releases/2.9  |  ad69f2ab2d78313e1111069fdd2539104fc4dab1  |  2023-12-26 20:29:09 +0000  |

import os
import sys
import subprocess

top = "DUMUX"
os.makedirs(top, exist_ok=True)


def runFromSubFolder(cmd, subFolder):
    folder = os.path.join(top, subFolder)
    try:
        subprocess.run(cmd, cwd=folder, check=True)
    except Exception as e:
        cmdString = ' '.join(cmd)
        sys.exit(
            "Error when calling:\n{}\n-> folder: {}\n-> error: {}"
            .format(cmdString, folder, str(e))
        )


def installModule(subFolder, url, branch, revision):
    targetFolder = url.split("/")[-1]
    if targetFolder.endswith(".git"):
        targetFolder = targetFolder[:-4]
    if not os.path.exists(targetFolder):
        runFromSubFolder(['git', 'clone', url, targetFolder], '.')
        runFromSubFolder(['git', 'checkout', branch], subFolder)
        runFromSubFolder(['git', 'reset', '--hard', revision], subFolder)
    else:
        print(
            f"Skip cloning {url} since target '{targetFolder}' already exists."
        )


def applyPatch(subFolder, patch):
    sfPath = os.path.join(top, subFolder)
    patchPath = os.path.join(sfPath, 'tmp.patch')
    with open(patchPath, 'w') as patchFile:
        patchFile.write(patch)
    runFromSubFolder(['git', 'apply', 'tmp.patch'], subFolder)
    os.remove(patchPath)

print("Installing dune-alugrid")
installModule("dune-alugrid", "https://gitlab.dune-project.org/extensions/dune-alugrid.git", "origin/releases/2.9", "ce66ce4d260ba371d730e38cff33eb27d4a19507", )

print("Installing dune-istl")
installModule("dune-istl", "https://gitlab.dune-project.org/core/dune-istl.git", "origin/releases/2.9", "1582b9e200ad098d0f00de2c135f9eed38508319", )

print("Installing dune-grid")
installModule("dune-grid", "https://gitlab.dune-project.org/core/dune-grid.git", "origin/releases/2.9", "75b66b0ebf0656e21af08798188b3d2848c9574d", )

print("Installing dumux")
installModule("dumux", "https://git.iws.uni-stuttgart.de/dumux-repositories/dumux.git", "origin/releases/3.8", "c8f61c1f81ca511415c656e834cc0ded17572025", )

print("Installing dune-localfunctions")
installModule("dune-localfunctions", "https://gitlab.dune-project.org/core/dune-localfunctions.git", "origin/releases/2.9", "f2c7cfb96327fbfd29744dccf5eac015a1dfa06f", )

print("Installing Stievano2026a")
installModule("Stievano2026a", "https://github.com/cerebral-flow-lab/code-1D3Doxygen-dumux.git", "origin/main", "da1ce776e88bcffb7c282d7928710d5165fecca5", )

print("Installing dune-geometry")
installModule("dune-geometry", "https://gitlab.dune-project.org/core/dune-geometry.git", "origin/releases/2.9", "7d5b1d81ad997f81637ac97f753f80a64ff9cdb0", )

print("Installing dune-foamgrid")
installModule("dune-foamgrid", "https://gitlab.dune-project.org/extensions/dune-foamgrid.git", "origin/releases/2.9", "2bf9fe68e6ccaa389adbdbdeff41557b99ed0375", )

print("Installing dune-common")
installModule("dune-common", "https://gitlab.dune-project.org/core/dune-common.git", "origin/releases/2.9", "ad69f2ab2d78313e1111069fdd2539104fc4dab1", )

print("Applying patch for uncommitted changes in dumux")
patch = """
diff --git a/dumux/io/vtkoutputmodule.hh b/dumux/io/vtkoutputmodule.hh
index f14fc51c3..6373bb8fa 100644
--- a/dumux/io/vtkoutputmodule.hh
+++ b/dumux/io/vtkoutputmodule.hh
@@ -119,8 +119,8 @@ public:
         // Automatically deduce the field type ...
         if(fieldType == Vtk::FieldType::automatic)
         {
-            if(numElemDofs == numVertexDofs)
-                DUNE_THROW(Dune::InvalidStateException, \"Automatic deduction of FieldType failed. Please explicitly specify FieldType::element or FieldType::vertex.\");
+            //if(numElemDofs == numVertexDofs)
+                //DUNE_THROW(Dune::InvalidStateException, \"Automatic deduction of FieldType failed. Please explicitly specify FieldType::element or FieldType::vertex.\");
 
             if(v.size() == numElemDofs)
                 fieldType = Vtk::FieldType::element;
diff --git a/dumux/multidomain/embedded/couplingmanager1d3d_average.hh b/dumux/multidomain/embedded/couplingmanager1d3d_average.hh
index 1b4359900..dff5fcc67 100644
--- a/dumux/multidomain/embedded/couplingmanager1d3d_average.hh
+++ b/dumux/multidomain/embedded/couplingmanager1d3d_average.hh
@@ -424,6 +424,13 @@ public:
         return this->problem(lowDimIdx).spatialParams().radius(data.lowDimElementIdx());
     }
 
+    //! Return a reference to the bulk problem
+    Scalar hematocrit(std::size_t id) const
+    {
+        const auto& data = this->pointSourceData()[id];
+        return this->problem(lowDimIdx).spatialParams().Grid_Discharge_hematocrit(data.lowDimElementIdx());
+    }
+
     //! The volume the lower dimensional domain occupies in the bulk domain element
     // For one-dimensional low dim domain we assume radial tubes
     Scalar lowDimVolume(const Element<bulkIdx>& element) const
diff --git a/dumux/multidomain/embedded/couplingmanager1d3d_surface.hh b/dumux/multidomain/embedded/couplingmanager1d3d_surface.hh
index abe49d743..e4bd0d0e9 100644
--- a/dumux/multidomain/embedded/couplingmanager1d3d_surface.hh
+++ b/dumux/multidomain/embedded/couplingmanager1d3d_surface.hh
@@ -429,6 +429,19 @@ public:
         return this->problem(lowDimIdx).spatialParams().radius(data.lowDimElementIdx());
     }
 
+    //! Return a reference to the bulk problem
+    Scalar innerRadius(std::size_t id) const
+    {
+     \t   const auto& data = this->pointSourceData()[id];
+     \t   return this->problem(lowDimIdx).spatialParams().vesselRadius(data.lowDimElementIdx());
+    }
+
+    Scalar hematocrit(std::size_t id) const
+    {
+        const auto& data = this->pointSourceData()[id];
+        return this->problem(lowDimIdx).spatialParams().Grid_Discharge_hematocrit(data.lowDimElementIdx());
+    }
+
     //! The volume the lower dimensional domain occupies in the bulk domain element
     // For one-dimensional low dim domain we assume radial tubes
     Scalar lowDimVolume(const Element<bulkIdx>& element) const
"""
applyPatch("dumux", patch)

print("Configuring project")
runFromSubFolder(
    ['./dune-common/bin/dunecontrol', '--opts=dumux/cmake.opts', 'all'],
    '.'
)
