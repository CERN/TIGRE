from __future__ import division

import copy
import time

import numpy as np
from tigre.utilities.cuda_interface._AwminTV import AwminTV
from tigre.utilities.cuda_interface._minTV import minTV
from tigre.utilities.cuda_interface._minPICCS import minPICCS
from tigre.algorithms.single_pass_algorithms import FDK
from tigre.utilities.Atb import Atb
from tigre.utilities.Ax import Ax
from tigre.utilities.im3Dnorm import im3DNORM
from tigre.utilities.init_multigrid import init_multigrid
from tigre.utilities.order_subsets import order_subsets
from tigre.utilities.Measure_Quality import Measure_Quality as MQ
from tigre.utilities.gpu import GpuIds

"""
This module is where the umbrella class IterativeReconAlg is located
which is the umbrella class to all the other algorithms apart from
the single pass type algorithms.
"""

# coding: utf8


if hasattr(time, "perf_counter"):
    default_timer = time.perf_counter
else:
    default_timer = time.clock


def _masked_residual(observed, prediction, valid, weights=None):
    """Consume the projector buffer and never do arithmetic on invalid rays."""
    dtype = np.result_type(observed, prediction)
    if weights is not None:
        dtype = np.result_type(dtype, weights.dtype)
    result = prediction if prediction.dtype == dtype else np.empty(prediction.shape, dtype=dtype)
    np.subtract(observed, prediction, where=valid, out=result)
    if weights is not None:
        np.multiply(result, weights, where=valid, out=result)
    np.copyto(result, 0, where=~valid)
    return result


class IterativeReconAlg(object):
    """
    Parameters
    ----------
    :param proj: (np.ndarray, dtype=np.float32)
    Input data, shape = (nangles, geo.nDetector)

    :param geo: (tigre.geometry)
    Geometry of detector and image (see examples/Demo code)

    :param angles: (np.ndarray , dtype=np.float32)
    angles of projection, shape = (nangles,3)

    :param niter: (int)
    number of iterations for reconstruction algorithm

    :param kwargs: (dict)
    optional parameters

    Keyword Arguments
    -----------------
    :keyword blocksize: (int)
        number of angles to be included in each iteration
        of proj and backproj for OS_SART
    :keyword lmbda: (np.float64)
        Sets the value of the hyperparameter.

    :keyword lmbda_red: (np.float64)
        Reduction of lmbda every iteration
        lmbda=lmbda_red*lmbda. Default is 1

    :keyword init: (str)
        Describes different initialization techniques.
               None      : Initializes the image to zeros (default)
              "FDK"      : initializes image to FDK reconstruction

    :keyword verbose:  (Boolean)
        Feedback print statements for algorithm progress
        default=True

    :keyword OrderStrategy : (str)
        Chooses the subset ordering strategy. Options are:
                 "ordered"        : uses them in the input order, but
                                    divided
                 "random"         : orders them randomly

    :keyword tviter: (int)
        For algorithms that make use of a tvdenoising step in their
        iterations. This includes:

            OS_SART_TV
            ASD_POCS
            AWASD_POCS
            FISTA

    :keyword tvlambda: (float)
        For algorithms that make use of a tvdenoising step in their
        iterations.

            OS_SART_TV
            FISTA

    Usage
    --------
    >>> import numpy as np
    >>> import tigre
    >>> import tigre.algorithms as algs
    >>> from tigre.demos.Test_data import data_loader
    >>> geo = tigre.geometry(mode='cone',default_geo=True,
    >>>                         nVoxel=np.array([64,64,64]))
    >>> angles = np.linspace(0, 2 * np.pi, 100, endpoint=False)
    >>> src_img = data_loader.load_head_phantom(geo.nVoxel)
    >>> proj = tigre.Ax(src_img,geo,angles)
    >>> output = algs.iterativereconalg(proj,geo,angles,niter=50
    >>>                                 blocksize=20)

    tigre.demos.run() to launch ipython notebook file with examples.


    --------------------------------------------------------------------
    This file is part of the TIGRE Toolbox

    Copyright (c) 2015, University of Bath and
                        CERN-European Organization for Nuclear Research
                        All rights reserved.

    License:            Open Source under BSD.
                        See the full license at
                        https://github.com/CERN/TIGRE/license.txt

    Contact:            tigre.toolbox@gmail.com
    Codes:              https://github.com/CERN/TIGRE/
    --------------------------------------------------------------------
    Coded by:          MATLAB (original code): Ander Biguri
                       PYTHON : Reuben Lindroos
    """

    _supports_sinogram_mask = False

    def __init__(self, proj, geo, angles, niter, **kwargs):

        self.proj = proj
        self.angles = angles
        self.geo = geo
        self.niter = niter

        self.geo.check_geo(angles)

        options = dict(
            blocksize=20,
            lmbda=1,
            lmbda_red=1,
            OrderStrategy=None,
            Quameasopts=None,
            groundTruth=None,
            init=None,
            verbose=True,
            noneg=True,
            computel2=False,
            dataminimizing="art_data_minimizing",
            name="Iterative Reconstruction",
            sup_kw_warning=False,
            gpuids=None,
            niter_outer=4,
            restart=True,
            check_residual=True,
            sinogram_mask=None,
        )
        allowed_keywords = [
            "V",
            "W",
            "log_parameters",
            "angleblocks",
            "angle_index",
            "alpha",
            "alpha_red",
            "rmax",
            "maxl2err",
            "delta",
            "regularization",
            "tviter",
            "tvlambda",
            "hyper",
            "fista_p",
            "fista_q",
            "niter_outer",
            "prior",
            "prior_ratio",
        ]
        # numpy 2.4 made casting from single valued arrays to scalars deprecated. This is a list of keywords that are single valued and should be cast to scalars if they are given as single valued arrays.
        single_valued_keywords = [
            "alpha",
            "alpha_red",
            "rmax",
            "maxl2err",
            "delta",
            "tviter",
            "tvlambda",
            "hyper",
            "fista_p",
            "fista_q",
            "niter_outer",
            "prior_ratio",
            "lmbda",
            "lmbda_red",
            "blocksize",
            "niter_outer",
        ]
        self.__dict__.update(options)
        self.__dict__.update(**kwargs)
        for kw in kwargs.keys():
            if kw not in options and (kw not in allowed_keywords):
                if self.verbose:
                    if not kwargs.get("sup_kw_warning"):
                        # Note: might not want this warning (typo checking).
                        print(
                            "Warning: "
                            + kw
                            + " not recognized as default parameter for instance of IterativeReconAlg."  # noqa: E501
                        )
            if kw in single_valued_keywords:
                if isinstance(kwargs[kw], np.ndarray):
                    if kwargs[kw].size == 1:
                        self.__dict__[kw] = kwargs[kw].item()
        if self.sinogram_mask is not None:
            self._prepare_sinogram_mask()
        if self.angles.ndim == 1:
            a1 = self.angles
            a2 = np.zeros(self.angles.shape[0], dtype=np.float32)
            self.angles = np.vstack((a1, a2, a2)).T
        if not all([hasattr(self, "angleindex"), hasattr(self, "angleblocks")]):
            self.set_angle_index()
        if not hasattr(self, "W"):
            self.set_w()
        if not hasattr(self, "V"):
            self.set_v()
        if not hasattr(self, "res"):
            self.set_res()
        if self.verbose:
            self.tic = 0  # preparation for _estimate_time_until_completion()
        # make it a list
        if self.Quameasopts is not None:
            self.Quameasopts = (
                [self.Quameasopts] if isinstance(self.Quameasopts, str) else list(self.Quameasopts)
            )
        if self.groundTruth is not None:
            # As MATLAB's 'groundTruth': the quality measures compare each iterate with this image
            # instead of the previous iterate, and the error norm ||x - groundTruth|| is added.
            self.groundTruth = np.asarray(self.groundTruth, dtype=np.float32)
            if self.groundTruth.shape != tuple(self.res.shape):
                raise ValueError(
                    "groundTruth should have the image's shape, " + str(tuple(self.res.shape))
                    + ", got " + str(self.groundTruth.shape)
                )
            self.Quameasopts = (self.Quameasopts or []) + ["error_norm"]
        if self.Quameasopts is not None:
            setattr(self, "lq", np.zeros([len(self.Quameasopts), niter]))  # quameasoptslist
        else:
            setattr(self, "lq", np.zeros([0, niter]))  # quameasoptslist
        setattr(self, "l2l", np.zeros([1, niter]))  # l2list

    def _prepare_sinogram_mask(self):
        if not self._supports_sinogram_mask or self.dataminimizing != "art_data_minimizing":
            raise ValueError("sinogram_mask is supported only by SART, OS-SART and SIRT")
        mask = np.asarray(self.sinogram_mask)
        if mask.shape not in (self.proj.shape, self.proj.shape[1:]):
            raise ValueError("sinogram_mask must match the sinogram or a single detector frame")
        if mask.dtype.kind not in "biuf" or (
            mask.dtype.kind != "b" and not np.all((mask == 0) | (mask == 1))
        ):
            raise ValueError("sinogram_mask must contain only 0 (ignore) or 1 (use)")
        if not np.any(mask):
            raise ValueError("sinogram_mask must keep at least one ray")
        self.sinogram_mask = None if np.all(mask) else mask.astype(bool, copy=False)
        if self.sinogram_mask is not None and isinstance(self.init, str):
            if self.init in ("FDK", "multigrid"):
                raise ValueError("sinogram_mask requires zero initialization or an initial image")

    def set_w(self):
        """
        Calculates value of W if this is not given.
        :return: None
        """
        geox = copy.deepcopy(self.geo)
        geox.sVoxel[1:] = geox.sDetector[1:] * 1.1  # a bit larger to avoid zeros in projections
        geox.sVoxel[0] = max(geox.sDetector[0], geox.sVoxel[0])

        geox.nVoxel = np.array([2, 2, 2])
        geox.dVoxel = geox.sVoxel / geox.nVoxel
        W = Ax(
            np.ones(geox.nVoxel, dtype=np.float32), geox, self.angles, "Siddon", gpuids=self.gpuids
        )
        W[W <= min(self.geo.dVoxel / 2)] = np.inf
        W = 1.0 / W
        W[W > 0.1] = 0.1
        setattr(self, "W", W)

    def set_v(self):
        """
        Computes value of V parameter if this is not given.
        :return: None
        """
        block_count = len(self.angleblocks)
        geo = self.geo
        V = np.ones((block_count, geo.nVoxel[1], geo.nVoxel[2]), dtype=np.float32)

        for i in range(block_count):
            if geo.mode != "parallel":

                geox = copy.deepcopy(self.geo)
                geox.angles = self.angleblocks[i]

                geox.DSD = geo.DSD[self.angle_index[i]]
                geox.DSO = geo.DSO[self.angle_index[i]]
                geox.offOrigin = geo.offOrigin[self.angle_index[i], :]
                geox.offDetector = geo.offDetector[self.angle_index[i], :]
                geox.rotDetector = geo.rotDetector[self.angle_index[i], :]
                geox.COR = geo.COR[self.angle_index[i]]

                # shrink the volume size to avoid zeros in backprojection
                geox.sVoxel = (
                    geox.sVoxel * np.max(geox.sVoxel[1:] / np.linalg.norm(geox.sVoxel[1:])) * 0.9
                )
                geox.dVoxel = geox.sVoxel / geox.nVoxel
                proj_one = np.ones(
                    (len(self.angleblocks[i]), geo.nDetector[0], geo.nDetector[1]), dtype=np.float32
                )
                V[i] = Atb(proj_one, geox, self.angleblocks[i], "FDK", gpuids=self.gpuids).mean(
                    axis=0
                )

            else:
                V[i] *= len(self.angleblocks[i])
        V[V == 0.0] = np.inf

        self.V = V

    def set_res(self):
        """
        Calculates initial value for res if this is not given.
        :return: None
        """
        self.res = np.zeros(self.geo.nVoxel, dtype=np.float32)
        init = self.init
        verbose = self.verbose
        if isinstance(init, str):
            if init == "multigrid":
                if verbose:
                    print("init multigrid in progress...")
                    print("default blocksize=1 for init_multigrid(OS_SART)")
                self.res = init_multigrid(self.proj, self.geo, self.angles, alg="SART")
                if verbose:
                    print("init multigrid complete.")
            if init == "FDK":
                self.res = np.maximum(FDK(self.proj, self.geo, self.angles), 0)

        elif isinstance(init, np.ndarray):
            if (self.geo.nVoxel == init.shape).all():
                self.res = init
            else:
                raise ValueError("wrong dimension of array for initialization")
        elif init is not None:
            raise ValueError("wrong value for initialization")

    def set_angle_index(self):
        """
        sets angle_index and angleblock if this is not given.
        :return: None
        """
        self.angleblocks, self.angle_index = order_subsets(
            self.angles, self.blocksize, self.OrderStrategy
        )
        # With blocksize 1, order_subsets returns each block as a single (3,) angle row and
        # a scalar index. Ax/Atb read a 1D (3,) array as three angles (alpha, theta, psi),
        # so keep the blocks 2D (k, 3) and the indices 1D (k,), as they are for blocksize > 1.
        self.angleblocks = [np.atleast_2d(block) for block in self.angleblocks]
        self.angle_index = [np.atleast_1d(index) for index in self.angle_index]

    def run_main_iter(self):
        """
        Goes through the main iteration for the given configuration.
        :return: None
        """
        Quameasopts = self.Quameasopts

        for i in range(self.niter):

            res_prev = None
            if Quameasopts is not None:
                res_prev = copy.deepcopy(self.res)
            if self.verbose:
                self._estimate_time_until_completion(i)

            getattr(self, self.dataminimizing)()
            self.error_measurement(res_prev, i)
            # relaxation reduction, as in MATLAB's SART/OS_SART/SIRT
            self.lmbda *= self.lmbda_red

    def art_data_minimizing(self):
        geo = copy.deepcopy(self.geo)

        for j in range(len(self.angleblocks)):

            angle = self.angleblocks[j]
            angle_indices = self.angle_index[j]

            # slice parameters if needed
            geo.offOrigin = self.geo.offOrigin[angle_indices]
            geo.offDetector = self.geo.offDetector[angle_indices]
            geo.rotDetector = self.geo.rotDetector[angle_indices]
            geo.DSD = self.geo.DSD[angle_indices]
            geo.DSO = self.geo.DSO[angle_indices]
            geo.COR = self.geo.COR[angle_indices]

            self.update_image(geo, angle, j)

            if self.noneg:
                np.clip(self.res, 0, None, out=self.res)

    def minimizeTV(self, res_prev, dtvg):
        if self.gpuids is None:
            self.gpuids = GpuIds()
        return minTV(res_prev, dtvg, self.numiter_tv, self.gpuids)

    def minimizeTV_prior(self, res_prev, dtvg, prior, ratio):
        if self.gpuids is None:
            self.gpuids = GpuIds()
        return minPICCS(res_prev, prior, dtvg, self.numiter_tv, ratio, self.gpuids)

    def minimizeAwTV(self, res_prev, dtvg):
        if self.gpuids is None:
            self.gpuids = GpuIds()
        return AwminTV(res_prev, dtvg, self.numiter_tv, self.delta, self.gpuids)

    def measure_quality(self, res_prev, iter):
        """The Quameasopts measures of the current image at column iter of lq:
        against res_prev, or against groundTruth if one was given."""
        if self.Quameasopts is not None and iter < self.lq.shape[1]:
            ref = res_prev if self.groundTruth is None else self.groundTruth
            self.lq[:, iter] = MQ(self.res, ref, self.Quameasopts)

    def error_measurement(self, res_prev, iter):
        if iter >= self.l2l.shape[1]:
            # PCSD (like MATLAB's) can run one iteration past niter
            return
        self.measure_quality(res_prev, iter)
        if self.computel2:
            prediction = Ax(self.res, self.geo, self.angles, "Siddon", gpuids=self.gpuids)
            if self.sinogram_mask is None:
                residual = self.proj - prediction
            else:
                residual = _masked_residual(self.proj, prediction, self.sinogram_mask)
            self.l2l[0, iter] = im3DNORM(residual, 2)

    def update_image(self, geo, angle, iteration):
        """
        VERBOSE:
         for j in range(angleblocks):
             angle = np.array([alpha[j]], dtype=np.float32)
             proj_err = proj[angle_index[j]] - Ax(res, geo, angle, 'Siddon')
             weighted_err = W[angle_index[j]] * proj_err
             backprj = Atb(weighted_err, geo, angle, 'FDK')
             weighted_backprj = 1 / V[angle_index[j]] * backprj
             res += weighted_backprj
             res[res<0]=0

        :return: None
        """

        ang_index = self.angle_index[iteration].astype(np.int32)

        # The same arithmetic as res += lmbda/V * Atb(W * (proj - Ax(res))), but in the arrays Ax and Atb return
        # instead of in new temporaries, and without copying proj and W when the block is every angle in order
        # (SIRT): each full-size temporary is a fresh allocation, and on host arrays these passes took as long
        # as the projector calls.
        whole = len(ang_index) == self.proj.shape[0] and np.array_equal(ang_index, np.arange(len(ang_index)))
        proj = self.proj if whole else self.proj[ang_index]
        W = self.W if whole else self.W[ang_index]
        err = Ax(self.res, geo, angle, "Siddon", gpuids=self.gpuids)
        if self.sinogram_mask is not None:
            valid = self.sinogram_mask
            if valid.ndim == 3 and not whole:
                valid = valid[ang_index]
            # Multiplying a residual by zero does not suppress invalid NaN/Inf.
            err = _masked_residual(proj, err, valid, W)
        elif err.dtype == np.result_type(proj, W, err):
            np.subtract(proj, err, out=err)
            err *= W
        else:  # a float64 proj or W: NumPy's promotion, as before
            err = W * (proj - err)
        upd = Atb(err, geo, angle, "FDK", gpuids=self.gpuids)
        del err
        factor = self.lmbda * 1.0 / self.V[iteration]
        if upd.dtype == np.result_type(upd, factor):
            upd *= factor
        else:
            upd = factor * upd
        self.res += upd

    def getres(self):
        return self.res

    def geterrors(self):
        if self.computel2:
            return np.concatenate((self.l2l, self.lq), axis=0)
        else:
            return self.lq

    def __str__(self):
        parameters = []
        for item in self.__dict__:
            if item == "geo":
                pass
            elif hasattr(self.__dict__.get(item), "shape"):
                if self.__dict__.get(item).ravel().shape[0] > 100:
                    parameters.append(item + " shape: " + str(self.__dict__.get(item).shape))
            else:
                parameters.append(item + ": " + str(self.__dict__.get(item)))

        return "\n".join(parameters)

    def _estimate_time_until_completion(self, iter):
        if iter == 0:
            print(str(self.name).upper() + " " + "algorithm in progress.")
            self.tic = default_timer()
        if iter == 1:
            toc = default_timer()

            remaining_time = (self.niter - 1) * (toc - self.tic)
            seconds = int(remaining_time)
            print(
                "Estimated time until completion : "
                + time.strftime("%H:%M:%S", time.gmtime(seconds))
            )
            print(
                "Algorithm will finish at        : "
                + time.strftime("%H:%M:%S", time.localtime(time.time() + remaining_time))
            )


def decorator(IterativeReconAlg, name=None, docstring=None):  # noqa: N803
    """
    Calls run_main_iter when parameters are given to it.

    :param IterativeReconAlg: obj, class
        instance of IterativeReconAlg
    :param name: str
        for name of func
    :param docstring: str
        other documentation that may need to be included from external source.
    :return: func

    Examples
    --------
    >>> import tigre
    >>> from tigre.demos.Test_data.data_loader import load_head_phantom
    >>> geo = tigre.geometry_default(high_resolution=False)
    >>> src = load_head_phantom(number_of_voxels=geo.nVoxel)
    >>> proj = Ax(src,geo,angles)
    >>> angles = np.linspace(0, 2 * np.pi, 100, endpoint=False)
    >>> iterativereconalg = decorator(IterativeReconAlg)
    >>> output = iterativereconalg(proj,geo,angles, niter=50)

    """

    def iterativereconalg(proj, geo, angles, niter, **kwargs):

        # Work on a copy: check_geo() expands fields to one value per angle, and the
        # algorithms may change others, which must not leak into the caller's geo.
        geo = copy.deepcopy(geo)
        geo.check_geo(angles)
        alg = IterativeReconAlg(proj, geo, angles, niter, **kwargs)
        if name is not None:
            alg.name = name
        alg.run_main_iter()
        if alg.computel2 or alg.Quameasopts is not None:
            return alg.getres(), alg.geterrors()
        else:
            return alg.getres()

    from tigre.algorithms._docs import DOCS

    if name in DOCS:
        iterativereconalg.__doc__ = DOCS[name]
        IterativeReconAlg.__doc__ = DOCS[name]
    elif docstring is not None:
        iterativereconalg.__doc__ = docstring + IterativeReconAlg.__doc__
    else:
        iterativereconalg.__doc__ = IterativeReconAlg.__doc__
    if name is not None:
        iterativereconalg.__name__ = name
        iterativereconalg.__qualname__ = name

    return iterativereconalg


iterativereconalg = decorator(IterativeReconAlg)
