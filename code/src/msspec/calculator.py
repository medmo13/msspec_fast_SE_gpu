#!/usr/bin/env python
# coding: utf-8
#
# Copyright © 2016-2020 - Rennes Physics Institute
#
# This file is part of msspec.
#
# msspec is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# msspec is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# You should have received a copy of the GNU General Public License
# along with this msspec.  If not, see <http://www.gnu.org/licenses/>.
#
# Source file  : src/msspec/calculator.py
# Last modified: Tue, 25 Oct 2022 16:21:38 +0200
# Committed by : Sylvain Tricot <sylvain.tricot@univ-rennes1.fr> 1666707698 +0200


"""
Module calculator
=================

This module contains different classes used to define a new calculator for
specific spectroscopies understood by MsSpec.

These spectroscopies are listed :ref:`here <globalparameters-spectroscopy>`.

There is one *calculator* class for each spectroscopy. The class name is based
on the spectroscopy name. For instance, the class for PhotoElectron Diffraction
is called :py:class:`_PED`.

The helper function :py:func:`calculator.MSSPEC` is used to create objects from
these classes by passing the kind of spectroscopy as a keyword argument.

For more information on MsSpec, follow this
`link <https://ipr.univ-rennes1.fr/msspec>`__

"""

import inspect
import logging
import os
import re
import resource
import shutil
import sys
import tempfile
import time
from collections import OrderedDict
from datetime import datetime
from io import StringIO
from shutil import copyfile
from shutil import rmtree
from subprocess import PIPE
from subprocess import Popen

import ase.atom
import ase.atoms
import ase.data
from ase.io.extxyz import write_xyz
import numpy as np
from ase.calculators.calculator import Calculator
from terminaltables.ascii_table import AsciiTable

from msspec import iodata
from msspec._blas import openblas_threads
from msspec.expansion_backend import (
    DEFAULT_SPARSE_BOND_CUTOFF,
    describe_expansion_variant,
    select_expansion_backend,
    expansion_environment,
    normalize_expansion_mode,
    resolve_ped_algorithm,
)
from msspec.inversion_backend import (select_backend, backend_environment,
    serialized_native, GPUBackendError)
from msspec.phagen_backend import (
    normalize_phagen_backend,
    normalize_phagen_precision,
    phagen_env,
    phagen_get_last_stats,
    resolve_phagen_precision,
    select_phagen_backend,
)
from msspec.calcio import CompCurveIO
from msspec.calcio import PhagenIO
from msspec.calcio import SpecIO
from msspec.data import electron_be
from msspec.misc import get_call_info
from msspec.misc import get_level_from_electron_configuration
from msspec.misc import log_process_output
from msspec.misc import LOGGER
from msspec.misc import set_log_output
from msspec.misc import UREG
from msspec.misc import XRaySource
from msspec.parameters import CalculationParameters
from msspec.parameters import CompCurveParameters
from msspec.parameters import CompCurveGeneralParameters
from msspec.parameters import DetectorParameters
from msspec.parameters import EIGParameters
from msspec.parameters import GlobalParameters
from msspec.parameters import MuffintinParameters
from msspec.parameters import PEDParameters
from msspec.parameters import PhagenMallocParameters
from msspec.parameters import PhagenParameters
from msspec.parameters import ScanParameters
from msspec.parameters import SourceParameters
from msspec.parameters import SpecMallocParameters
from msspec.parameters import SpecParameters
from msspec.parameters import TMatrixParameters
from msspec.phagen_cache import normalized_input_digest
from msspec.phagen_cache import normalized_input_digest_text
from msspec.phagen_cache import validate_phagen_cache
from msspec.phagen_cache import write_phagen_cache_manifest
from msspec.phagen_cache import write_derived_phagen_cache_manifest
from msspec.phagen.fortran import libphagen as phagen_library
from msspec.phagen.fortran.libphagen import main as do_phagen
from msspec.spec.fortran import _eig_mi
from msspec.spec.fortran import _eig_pw
from msspec.spec.fortran import _phd_mi_noso_nosp_nosym
from msspec.spec.fortran import _phd_se_noso_nosp_nosym
from msspec.spec.fortran import _phd_ce_noso_nosp_nosym
from msspec.spec.fortran import _comp_curves
from msspec.utils import get_atom_index


class _MSCALCULATOR(Calculator):
    """
    This class defines an ASE calculator for doing Multiple scattering
    calculations.
    """
    implemented_properties = ['', ]
    __data = {}

    def __init__(self, spectroscopy='PED', algorithm='expansion',
                 polarization=None, dichroism=None, spinpol=False,
                 folder='./calc', txt='-', nthreads=None, blas_threads=None,
                 backend=None, gpu_precision='refined', gpu_memory_limit_mb=None,
                 expansion_mode=None, bond_cutoff=None,
                 phagen_precision=None, phagen_backend=None, **kwargs):
        stdout = sys.stdout
        if isinstance(txt, str) and txt != '-':
                stdout = open(txt, 'w')
        #elif isinstance(txt, buffer):
        #    stdout = txt
        elif txt == None:
            stdout = open('/dev/null', 'a')
        #set_log_output(stdout)
        ########################################################################
        LOGGER.debug('Initialization of %s', self.__class__.__name__)
        LOGGER.debug(get_call_info(inspect.currentframe()))
        ########################################################################
        # Init the upper class
        Calculator.__init__(self, **kwargs)

        if nthreads is None:
            self._nthreads_explicit = False
            self.nthreads = 1
        elif isinstance(nthreads, bool) or not isinstance(nthreads, int) or nthreads < 1:
            raise ValueError('nthreads must be a positive integer or None')
        else:
            self._nthreads_explicit = True
            self.nthreads = nthreads
        if (blas_threads is not None and
                (isinstance(blas_threads, bool) or
                 not isinstance(blas_threads, int) or blas_threads < 1)):
            raise ValueError('blas_threads must be a positive integer or None')
        self.blas_threads = blas_threads

        if spectroscopy == 'PED':
            algorithm, alg_requested, backend, expansion_mode, bond_cutoff = resolve_ped_algorithm(
                algorithm,
                backend=backend,
                expansion_mode=expansion_mode,
                bond_cutoff=bond_cutoff,
            )
            self.algorithm_requested = alg_requested
        else:
            backend = normalize_phagen_backend(backend, param_name='backend')
            if expansion_mode is not None or bond_cutoff is not None:
                raise ValueError(
                    "expansion_mode and bond_cutoff are only supported for spectroscopy='PED'"
                )
            if algorithm not in ('expansion', 'inversion', 'correlation', 'power'):
                raise ValueError(
                    f"algorithm={algorithm!r} is only supported for spectroscopy='PED'"
                )
            self.algorithm_requested = algorithm

        if gpu_precision not in ('refined', 'fast'):
            raise ValueError("gpu_precision must be 'refined' or 'fast'")
        if gpu_memory_limit_mb is not None and (isinstance(gpu_memory_limit_mb, bool)
                or not isinstance(gpu_memory_limit_mb, int) or gpu_memory_limit_mb < 1):
            raise ValueError('gpu_memory_limit_mb must be a positive integer or None')
        if backend in ('gpu', 'hybrid') and (spectroscopy != 'PED' or algorithm not in ('inversion', 'expansion') or spinpol):
            raise ValueError('GPU backend supports non-spin-polarized PED only')
        self.backend = backend
        self.gpu_precision = gpu_precision
        self.gpu_memory_limit_mb = gpu_memory_limit_mb
        self.phagen_precision = normalize_phagen_precision(phagen_precision)
        self.phagen_backend = normalize_phagen_backend(phagen_backend, param_name='phagen_backend')
        self._inversion_extension = None

        ########################################################################
        LOGGER.debug('    create low level parameters')
        ########################################################################
        self.phagen_parameters = PhagenParameters()
        self.phagen_malloc_parameters = PhagenMallocParameters()
        self.spec_parameters = SpecParameters()
        self.spec_malloc_parameters = SpecMallocParameters()

        ########################################################################
        LOGGER.debug('    create higher level parameters')
        ########################################################################
        self.tmatrix_parameters = TMatrixParameters(self.phagen_parameters)
        self.muffintin_parameters = MuffintinParameters(self.phagen_parameters,
                                                        self.spec_parameters)


        self.global_parameters = GlobalParameters(self.phagen_parameters,
                                                  self.spec_parameters)

        if spectroscopy == 'PED':
            self.spectroscopy_parameters = PEDParameters(self.phagen_parameters,
                                                         self.spec_parameters)
        elif spectroscopy == 'EIG':
            self.spectroscopy_parameters = EIGParameters(self.phagen_parameters,
                                                         self.spec_parameters)
        else:
            raise NameError('No such spectroscopy')

        self.source_parameters = SourceParameters(self.global_parameters,
                                                  self.phagen_parameters,
                                                  self.spec_parameters)

        self.detector_parameters = DetectorParameters(self.global_parameters,
                                                      self.phagen_parameters,
                                                      self.spec_parameters)

        self.scan_parameters = ScanParameters(self.global_parameters,
                                              self.phagen_parameters,
                                              self.spec_parameters)

        self.calculation_parameters = CalculationParameters(
            self.global_parameters, self.phagen_parameters, self.spec_parameters)

        # initialize all parameters with defaults values
        LOGGER.info("Set default values =========================================")
        for p in (list(self.global_parameters) +
                  list(self.muffintin_parameters) +
                  list(self.tmatrix_parameters) +
                  list(self.source_parameters) +
                  list(self.detector_parameters) +
                  list(self.scan_parameters) +
                  list(self.calculation_parameters) +
                  list(self.spectroscopy_parameters)):
            p.set(p.default)
        LOGGER.info("End of default values ======================================")

        # updated global parameters with provided keywords
        self.global_parameters.spectroscopy = spectroscopy
        self.global_parameters.algorithm = algorithm
        self.global_parameters.polarization = polarization
        self.global_parameters.dichroism = dichroism
        self.global_parameters.spinpol = spinpol
        self.global_parameters.folder = folder

        if expansion_mode is not None:
            self.calculation_parameters.set_parameter('expansion_mode', expansion_mode)
        if bond_cutoff is not None:
            self.calculation_parameters.set_parameter('bond_cutoff', bond_cutoff)



        self.phagenio = PhagenIO(self.phagen_parameters,
                                 self.phagen_malloc_parameters)
        self.specio = SpecIO(self.spec_parameters,
                             self.spec_malloc_parameters,
                             self.phagenio)

        ########################################################################
        LOGGER.debug('    create a space dedicated to the calculation')
        ########################################################################
        self.init_folder = os.getcwd()
        #self.msspec_folder = os.path.join(MSSPEC_ROOT)
        self.tmp_folder = os.path.abspath(folder)
        LOGGER.debug('    folder: \'%s\'', self.tmp_folder)
        if not os.path.exists(self.tmp_folder):
            os.makedirs(self.tmp_folder)
            os.makedirs(os.path.join(self.tmp_folder, 'input'))
            os.makedirs(os.path.join(self.tmp_folder, 'output'))
        #copyfile(os.path.join(self.msspec_folder, 'ase', 'Makefile'),
        #         os.path.join(self.tmp_folder, 'Makefile'))

        #os.chdir(self.tmp_folder)

        #inv = cor = 'NO'
        #if algorithm == 'expansion':
        #    pass
        #elif algorithm == 'inversion':
        #    inv = 'YES'
        #elif algorithm == 'correlation':
        #    cor = 'YES'

        # spin orbit resolved (not yet)
        #sorb = 'NO'

        # spin resolved
        #dichro_spinpol = False
        #if dichroism in ('sum_over_spin', 'spin_resolved'):
            dichro_spinpol = True

        #spin = 'NO'
        #if spinpol or dichro_spinpol:
        #    spin = 'YES'

        #if spin == 'YES':
        #    LOGGER.error('Option not implemented!')
        #    raise NotImplementedError(
        #        'Spin polarization is not implemeted yet!')


        calctype_spectro = self.spec_parameters.get_parameter('calctype_spectro')
        calctype_spectro = calctype_spectro.value
        #self._make_opts = (MSSPEC_ROOT, calctype_spectro, inv, cor,
        #                   spin, sorb, self.tmp_folder)

        # Initialize the working environment
        #self._make('init')

        self.modified = False

        self.resources = {}
        ########################################################################
        LOGGER.debug('    initialization done.\n')
        ########################################################################

    def _make(self, target):
        LOGGER.debug(get_call_info(inspect.currentframe()))
        os.chdir(self.tmp_folder)
        cmd = ("make__SPACE__ROOT_FOLDER=\"{}\"__SPACE__SPEC=\"{}\"__SPACE__INV=\"{}\"__SPACE__COR=\"{"
               "}\"__SPACE__"
               "SPIN=\"{}\"__SPACE__SO=\"{}\"__SPACE__CALC_FOLDER=\"{}\"__SPACE__{}").format(*(self._make_opts + (
            target,))).split('__SPACE__')
        #cmd = cmd.replace(' ', '\ ')
        #cmd = cmd.split('__SPACE__')

        LOGGER.debug('    the full command is: %s', cmd)

        child = Popen(cmd,stdout=PIPE, stderr=PIPE)
        logger_name = LOGGER.name
        if target == 'tmatrix':
            logger_name = 'Phagen'
        elif target == 'compute':
            logger_name = 'Spec'

        log_process_output(child, logger=logger_name)
        os.chdir(self.init_folder)

        if child.returncode != 0:
            LOGGER.error("Unable to successfully run the target: {}".format(target))
            sys.exit(1)


    def _guess_ke(self, level):
        """ Try to guess the kinetic energy based on the level and
            the source energy. If the kinetic energy cannot be infered
            because the level is not reported in the database, the returned
            value is None.
        """
        try:
            state = get_level_from_electron_configuration(level)
            absorber_atomic_number = self.atoms[self.atoms.absorber].number
            lines = electron_be[absorber_atomic_number]
            binding_energy = lines[state]
        except KeyError:
            # unable to find a binding energy in the database
            return None

        # let's assume work function energy (in eV)
        wf = 4.5
        source_energy = self.source_parameters.get_parameter('energy').value
        ke = source_energy - binding_energy - wf
        #return np.array(ke, dtype=float).flatten()
        return ke


    @serialized_native
    def run_phagen(self):
        t0 = time.time()
        input_fname = os.path.join(self.tmp_folder, 'input/input.ms')
        pot = self.tmatrix_parameters.potential
        # Reuse is default ON for muffin_tin (the digest covers every PHAGEN
        # input for that potential; external potentials have no verified
        # cache and stay explicit opt-in). MSSPEC_REUSE_PHAGEN=0 disables.
        pot_for_cache = self.tmatrix_parameters.potential
        explicit_reuse = os.environ.get('MSSPEC_REUSE_PHAGEN') == '1'
        if pot_for_cache == 'muffin_tin':
            reuse_cache = os.environ.get('MSSPEC_REUSE_PHAGEN') != '0'
        else:
            reuse_cache = explicit_reuse
        cache_manifest = None
        formatted_input_content = None
        formatted_input_digest = None
        has_inmem_format = hasattr(self.phagenio, 'format_input_content')
        req_ph_prec = getattr(self, 'phagen_precision', None)
        eff_ph_prec = resolve_phagen_precision(req_ph_prec)

        if reuse_cache:
            manifest_exists = os.path.isfile(
                os.path.join(self.tmp_folder, 'output', 'phagen_cache.json'))
            try:
                if pot != 'muffin_tin':
                    raise RuntimeError(
                        "MSSPEC_REUSE_PHAGEN currently supports only the "
                        "muffin_tin potential"
                    )
                if has_inmem_format:
                    formatted_input_content = self.phagenio.format_input_content()
                    expected_digest = normalized_input_digest_text(
                        formatted_input_content
                    )
                    formatted_input_digest = expected_digest
                else:
                    input_folder = os.path.dirname(input_fname)
                    fd, preview_fname = tempfile.mkstemp(
                        prefix='.input.ms.preview.', dir=input_folder
                    )
                    os.close(fd)
                    try:
                        self.phagenio.write_input_file(filename=preview_fname)
                        expected_digest = normalized_input_digest(preview_fname)
                    finally:
                        os.unlink(preview_fname)
                cache_manifest = validate_phagen_cache(
                    input_fname,
                    expected_digest,
                    os.path.join(self.tmp_folder, 'output'),
                    expected_precision=eff_ph_prec,
                )
                print('PHAGEN cache reused (verified manifest)', flush=True)
            except RuntimeError as error:
                if explicit_reuse:
                    raise
                if manifest_exists:
                    LOGGER.warning(
                        "PHAGEN cache validation failed (%s); running PHAGEN fresh",
                        error,
                    )
                else:
                    LOGGER.info(
                        "No PHAGEN reuse manifest (fresh run); running PHAGEN"
                    )
                reuse_cache = False
                cache_manifest = None

        backend_req = getattr(self, 'backend', None)
        ph_backend_req = getattr(self, 'phagen_backend', None)
        gpu_mem_limit = getattr(self, 'gpu_memory_limit_mb', None)
        ph_nthreads = (
            self.nthreads
            if getattr(self, '_nthreads_explicit', False)
            else None
        )
        gp = getattr(self, 'global_parameters', None)
        if (
            backend_req in ('gpu', 'hybrid')
            and gp is not None
            and (
                gp.spectroscopy != 'PED'
                or gp.algorithm not in ('inversion', 'expansion')
                or gp.spinpol
            )
        ):
            raise ValueError('GPU backend supports non-spin-polarized PED only')

        ph_params = getattr(self, 'phagen_parameters', None)
        unsupported_reason = None
        if ph_params is not None:
            if ph_params.calctype not in ('xpd', 'xas', 'led'):
                unsupported_reason = f'calctype={ph_params.calctype!r}'
            elif ph_params.eikappr != 'no':
                unsupported_reason = f'eikappr={ph_params.eikappr!r}'

        ph_selected, ph_requested, ph_reason = select_phagen_backend(
            backend_req,
            gpu_memory_limit_mb=gpu_mem_limit,
            use_cache=reuse_cache,
            external_potential=(pot != 'muffin_tin'),
            unsupported_reason=unsupported_reason,
            phagen_backend=ph_backend_req,
        )

        if not reuse_cache:
            if formatted_input_content is not None and hasattr(self.phagenio, 'write_input_content'):
                self.phagenio.write_input_content(
                    filename=input_fname, content=formatted_input_content
                )
            else:
                self.phagenio.write_input_file(filename=input_fname)

        # Write the external potential file
        if pot != 'muffin_tin':
            inpot_fname = os.path.join(self.tmp_folder, 'output/fort.2')
            pot.write(inpot_fname, self.phagenio.prototypical_atoms)
            # Make a copy of the input potential file
            dest = os.path.join(self.tmp_folder, 'input/extpot.dat')
            shutil.copy(inpot_fname, dest)

        # The legacy path regenerates PHAGEN outputs on every calculation.
        # Reuse is explicit and requires a matching, hash-verified manifest.
        native_stats = None
        os.chdir(os.path.join(self.tmp_folder, 'output'))
        try:
            if not reuse_cache:
                manifest_fname = os.path.join(
                    self.tmp_folder, 'output/phagen_cache.json'
                )
                if os.path.isfile(manifest_fname):
                    os.unlink(manifest_fname)
                with phagen_env(
                    ph_selected,
                    nthreads=ph_nthreads,
                    gpu_memory_limit_mb=gpu_mem_limit,
                    precision=eff_ph_prec,
                ):
                    do_phagen()
                    native_stats = phagen_get_last_stats()
                print('PHAGEN computed fresh (no reusable verified cache)', flush=True)
                shutil.copy('clus/clus.out', 'cluster.clu')
                shutil.copy('fort.35', 'tmatrix.tl')
                shutil.copy('fort.55', 'tmatrix.rad')
                try:
                    _, cache_manifest = write_phagen_cache_manifest(
                        input_fname, os.path.join(self.tmp_folder, 'output'),
                        producer_filename=phagen_library.__file__,
                        return_manifest=True,
                        input_digest=formatted_input_digest,
                        phagen_precision=eff_ph_prec,
                    )
                except (RuntimeError, OSError) as error:
                    LOGGER.warning(
                        "PHAGEN completed, but its outputs cannot be reused "
                        "as a verified cache: %s", error
                    )

            self.phagenio.load_tl_file('tmatrix.tl')
            self.phagenio.load_cluster_file('cluster.clu')
            if hasattr(self.phagenio, 'schedule_prototypical_atoms'):
                self.phagenio.schedule_prototypical_atoms('div/molinpot3.out')
            else:
                self.phagenio.load_prototypical_atoms('div/molinpot3.out')
        finally:
            os.chdir(self.init_folder)

        if ph_selected == 'auto' and native_stats is not None:
            resolved_bk = native_stats.get('backend_used')
            if resolved_bk in ('cpu', 'gpu', 'hybrid'):
                ph_selected = resolved_bk
                tot_envs = native_stats['molpot_gpu_envs'] + native_stats['molpot_cpu_envs']
                tot_tasks = native_stats['continuum_gpu_tasks'] + native_stats['continuum_cpu_tasks']
                ph_reason = (
                    f"smart auto -> {ph_selected} "
                    f"(precision={eff_ph_prec}, envs={tot_envs}, tasks={tot_tasks})"
                )

        resources = getattr(self, 'resources', None)
        if isinstance(resources, dict):
            res_updates = dict(
                phagen_time=time.time() - t0,
                phagen_backend=ph_selected,
                phagen_backend_requested=ph_requested,
                phagen_backend_reason=ph_reason,
                phagen_precision=eff_ph_prec,
                phagen_prototypes=getattr(self.phagenio, 'nat', None),
                phagen_cache_reused=bool(reuse_cache),
                phagen_host_rss_mb=round(
                    resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 2
                ),
            )
            if native_stats is not None:
                res_updates.update(
                    phagen_native_backend=native_stats['backend_used'],
                    phagen_molpot_gpu_envs=native_stats['molpot_gpu_envs'],
                    phagen_molpot_cpu_envs=native_stats['molpot_cpu_envs'],
                    phagen_continuum_gpu_tasks=native_stats['continuum_gpu_tasks'],
                    phagen_continuum_cpu_tasks=native_stats['continuum_cpu_tasks'],
                    phagen_gpu_vram_mb=(
                        0.0 if ph_selected == 'cpu' else native_stats.get('gpu_vram_mb', 0.0)
                    ),
                )
            resources.update(res_updates)
        return cache_manifest


    @serialized_native
    def run_spec(self, malloc={}):
        def get_li(level):
            orbitals = 'spdfghi'
            m = re.match(r'\d(?P<l>[%s])(\d/2)?' % orbitals, level)
            return orbitals.index(m.group('l'))

        #include_fname = os.path.join(self.tmp_folder, 'src/spec.inc')
        input_fname = os.path.join(self.tmp_folder, 'input/spec.dat')
        kdirs_fname = os.path.join(self.tmp_folder, 'input/kdirs.dat')

        mod0 = self.specio.write_input_file(filename=input_fname)
        #mod1 = self.specio.write_include_file(filename=include_fname)
        mod2 = self.specio.write_kdirs_file(filename=kdirs_fname)

        #self.modified = self.modified or mod0 or mod1 or mod2
        self.modified = self.modified or mod0 or mod2

        #self._make('tmatrix')
        #self._make('bin/spec')
        #t0 = time.time()
        #self._make('compute')
        #t1 = time.time()
        #self.resources['spec_time'] = t1 - t0
        self.modified = True
        if self.modified:
            #self.get_tmatrix()
            t0 = time.time()
            inversion = (self.global_parameters.spectroscopy == 'PED' and
                         self.global_parameters.algorithm == 'inversion')
            expansion = (self.global_parameters.spectroscopy == 'PED' and
                         self.global_parameters.algorithm == 'expansion')
            spec_backend = 'gpu' if self.backend == 'hybrid' else self.backend
            if spec_backend == 'gpu' and not (inversion or expansion):
                raise ValueError('GPU backend supports non-spin-polarized PED only')
            if inversion:
                order = max(sum(len(self.phagenio.tl[int(atom.get('proto_index')) - 1][ie])**2
                                for atom in self.atoms) for ie in range(self.phagenio.ne))
                nrhs = (get_li(self.spec_parameters.extra_level) + 2)**2
                requested = spec_backend
                precision = self.gpu_precision
                if requested is None:
                    legacy_gpu = any(os.environ.get(name) == '1' for name in
                        ('MSSPEC_GPU_ASSEMBLY', 'MSSPEC_GPU_MIXED_LU', 'MSSPEC_GPU_LU',
                         'MSSPEC_GPU_MIXED_QR', 'MSSPEC_GPU_LU_MIXED'))
                    requested = 'gpu' if legacy_gpu else 'auto'
                    if legacy_gpu and os.environ.get('MSSPEC_GPU_MIXED_LU_FAST') == '1':
                        precision = 'fast'
                module, selected, reason = select_backend(requested, order, nrhs,
                                                          self.gpu_memory_limit_mb)
                self._inversion_extension = module
                self.resources.update(algorithm_requested=self.algorithm_requested,
                    variant=f'inversion_{selected}',
                    backend_requested=requested, backend=selected,
                    backend_reason=reason, backend_extension=module.__file__,
                    gpu_precision=precision if selected == 'gpu' else None,
                    matrix_order=order)
                LOGGER.info('PED inversion backend=%s, n=%s: %s', selected, order, reason)
            if expansion:
                mode_param = normalize_expansion_mode(
                    self.calculation_parameters.expansion_mode
                )
                rcut_param = self.calculation_parameters.bond_cutoff
                exp_selected, exp_mode, exp_requested, exp_reason = select_expansion_backend(
                    spec_backend,
                    mode_param,
                    self.gpu_memory_limit_mb,
                    spinpol=self.global_parameters.spinpol,
                )
                if rcut_param is not None and float(rcut_param) > 0.0 and exp_mode != 'factorised':
                    raise ValueError("bond_cutoff requires expansion_mode='factorised'")
                if mode_param == 'factorised_full':
                    if rcut_param is not None and float(rcut_param) > 0.0:
                        raise ValueError(
                            "expansion_mode='factorised_full' cannot be combined with bond_cutoff > 0"
                        )
                    eff_rcut = None
                    rcut_for_env = 0.0
                elif mode_param == 'factorised_sparse':
                    if rcut_param is not None and float(rcut_param) <= 0.0:
                        raise ValueError(
                            "expansion_mode='factorised_sparse' requires a positive bond_cutoff in Angstroms"
                        )
                    if rcut_param is not None:
                        eff_rcut = float(rcut_param)
                    else:
                        env_rcut = os.environ.get('MSSPEC_EDGEDP_RCUT')
                        env_val = None
                        if env_rcut is not None:
                            try:
                                val = float(env_rcut)
                                if val > 0.0:
                                    env_val = val
                            except ValueError:
                                pass
                        eff_rcut = env_val if env_val is not None else DEFAULT_SPARSE_BOND_CUTOFF
                    rcut_for_env = eff_rcut
                else:
                    eff_rcut = None
                    if rcut_param is not None:
                        if float(rcut_param) > 0.0:
                            eff_rcut = float(rcut_param)
                    else:
                        env_rcut = os.environ.get('MSSPEC_EDGEDP_RCUT')
                        if env_rcut is not None:
                            try:
                                val = float(env_rcut)
                                if val > 0.0:
                                    eff_rcut = val
                            except ValueError:
                                pass
                    rcut_for_env = rcut_param
                variant = describe_expansion_variant(exp_mode, exp_selected, eff_rcut)
                self.resources.update(
                    algorithm_requested=self.algorithm_requested,
                    variant=variant,
                    backend_requested=exp_requested,
                    backend=exp_selected,
                    backend_reason=exp_reason,
                    expansion_mode=exp_mode,
                    bond_cutoff=eff_rcut,
                    gpu_memory_limit_mb=self.gpu_memory_limit_mb,
                )
                LOGGER.info(
                    'PED expansion variant=%s, mode=%s, backend=%s, bond_cutoff=%s: %s',
                    variant, exp_mode, exp_selected, eff_rcut, exp_reason,
                )
            # set/get the dimension values
            try:
                _nth = len(np.atleast_1d(self.scan_parameters.get_parameter('theta').value))
                _nph = len(np.atleast_1d(self.scan_parameters.get_parameter('phi').value))
            except Exception:
                _nth, _nph = 181, 361
            _ndim_need = len(self.atoms) * max(1, _nth) * max(1, _nph) * max(1, int(self.phagenio.ne)) * 2 + 1024
            _ndim_m = min(10_000_000, max(100000, _ndim_need))
            requirements = OrderedDict({
               'NATP_M'     : self.phagenio.nat,
               'NATCLU_M'   : len(self.atoms),
               'NAT_EQ_M'   : self.phagenio.nateqm,
               'N_CL_L_M'   : 1,
               'NE_M'       : self.phagenio.ne,
               'NL_M'       : self.phagenio.nlmax + 1,
               'LI_M'       : get_li(self.spec_parameters.extra_level) + 1,
               'NEMET_M'    : 1,
               'NO_ST_M'    : self.spec_parameters.calc_no,
               'NDIF_M'     : max(10, int(self.spec_parameters.calc_ndif)),
               'NSO_M'      : 2,
               'NTEMP_M'    : 1,
               'NODES_EX_M' : 3,
               'NSPIN_M'    : 1, # to change for spin dependent
               'NTH_M'      : 2000,
               'NPH_M'      : 8000,
               'NDIM_M'     : _ndim_m,
               'N_TILT_M'   : 11, # to change see extdir.f
               'N_ORD_M'    : 250,
               'NPATH_M'    : self.spec_malloc_parameters.NPATH_M,
               'NGR_M'      : 10,})

            # update with provided values
            for key, value in malloc.items():
                requirements[key] = value

            # set some automatic values for memory allocation
            for key, value in requirements.items():
                setattr(self.spec_malloc_parameters, key, value)

            # Get the spec function to launch
            if self.global_parameters.spectroscopy == 'PED':
                if self.global_parameters.algorithm == 'expansion':
                    do_spec = _phd_se_noso_nosp_nosym.run
                elif self.global_parameters.algorithm == 'inversion':
                    do_spec = self._inversion_extension.run
                elif self.global_parameters.algorithm == 'correlation':
                    do_spec = _phd_ce_noso_nosp_nosym.run
                else:
                    LOGGER.error("\'{}\' spectroscopy with \'{}\' algorithm is not "
                                 "an allowed combination.".format(self.global_parameters.spectroscopy,
                                 self.global_parameters.algorithm))
                    raise ValueError
            elif self.global_parameters.spectroscopy == 'EIG':
                if self.global_parameters.algorithm == 'inversion':
                    do_spec = _eig_mi.run
                elif self.global_parameters.algorithm == 'power':
                    do_spec = _eig_pw.run
                else:
                    LOGGER.error("\'{}\' spectroscopy with \'{}\' algorithm is not "
                                 "an allowed combination.".format(self.global_parameters.spectroscopy,
                                 self.global_parameters.algorithm))
                    raise ValueError
            else:
                LOGGER.error("\'{}\' spectroscopy is not supported yet.".format(self.global_parameters.spectroscopy))
                raise NotImplementedError

            if inversion:
                self._inversion_extension.msspec_set_threads(self.nthreads)

            # cannot use this, unfortunately
            #do_spec(*requirements.values())
            native_ctx = (
                expansion_environment(
                    exp_selected,
                    exp_mode,
                    bond_cutoff=rcut_for_env,
                    gpu_memory_limit_mb=self.gpu_memory_limit_mb,
                    nthreads=self.nthreads if self._nthreads_explicit else None,
                )
                if expansion
                else backend_environment(
                    selected if inversion else 'cpu',
                    precision if inversion else 'refined',
                )
            )
            os.chdir(os.path.join(self.tmp_folder, 'output'))
            try:
                with openblas_threads(self.blas_threads), native_ctx:
                    do_spec(
                        requirements['NATP_M'],
                        requirements['NATCLU_M'],
                        requirements['NAT_EQ_M'],
                        requirements['N_CL_L_M'],
                        requirements['NE_M'],
                        requirements['NL_M'],
                        requirements['LI_M'],
                        requirements['NEMET_M'],
                        requirements['NO_ST_M'],
                        requirements['NDIF_M'],
                        requirements['NSO_M'],
                        requirements['NTEMP_M'],
                        requirements['NODES_EX_M'],
                        requirements['NSPIN_M'],
                        requirements['NTH_M'],
                        requirements['NPH_M'],
                        requirements['NDIM_M'],
                        requirements['N_TILT_M'],
                        requirements['N_ORD_M'],
                        requirements['NPATH_M'],
                        requirements['NGR_M'])
                if inversion:
                    gpu_status, lapack_info = self._inversion_extension.msspec_get_backend_status()
                    if lapack_info:
                        raise RuntimeError(f'PED inversion factorization failed: LAPACK info {lapack_info}')
                    if selected == 'gpu' and gpu_status != 1:
                        self.resources.update(backend='cpu', backend_reason='native GPU fallback; see solver log')
                        if requested == 'gpu':
                            raise GPUBackendError('Requested GPU solve fell back to CPU; see solver log')
                        LOGGER.warning('GPU solver fell back to CPU; see solver log')
            finally:
                os.chdir(self.init_folder)

            t1 = time.time()
            self.resources['spec_time'] = t1 - t0

    def get_tmatrix(self):
        LOGGER.info("Getting the TMatrix...")
        LOGGER.debug(get_call_info(inspect.currentframe()))

        # If using an external potential, Phagen should be run twice,
        # the first time with the internal MT potential.
        pot = self.tmatrix_parameters.potential
        if pot != 'muffin_tin':
            LOGGER.info("Phagen is running first with MuffinTin potential...")
            self.tmatrix_parameters.potential = "muffin_tin"
            self.tmatrix_parameters.exchange_correlation = "hedin_lundqvist_complex"
            self.run_phagen()
            self.tmatrix_parameters.potential = pot

        source_manifest = self.run_phagen()
        derivation = {
            'max_tl': self.tmatrix_parameters.max_tl,
            'tl_threshold': self.tmatrix_parameters.tl_threshold,
        }
        if (source_manifest is not None and 'derivation' in source_manifest
                and source_manifest['derivation'] != derivation):
            raise RuntimeError(
                "Filtered PHAGEN cache has different basis settings; "
                "replay an unfiltered cache instead"
            )

        tl = self.phagenio.tl
        tl_threshold = self.tmatrix_parameters.get_parameter('tl_threshold')
        tl_threshold_val = tl_threshold.value
        if tl_threshold_val is not None:
            LOGGER.debug("    applying tl_threshold to %s...",
                         tl_threshold_val)
            go_on = True
            while go_on:
                go_on = False
                for ia in range(self.phagenio.nat):
                    for ie in range(self.phagenio.ne):
                        last_tl = tl[ia][ie][-1, -2:]
                        # convert to complex
                        last_tl = last_tl[0] + last_tl[1] * 1j
                        if np.abs(last_tl) < tl_threshold_val:
                            # remove last line of tl
                            tl[ia][ie] = tl[ia][ie][:-1, :]
                            go_on = True

        max_tl = self.tmatrix_parameters.get_parameter('max_tl').value
        cluster = self.phagen_parameters.get_parameter('atoms').value

        if max_tl is not None:
            LOGGER.debug("    applying max_tl: %s", max_tl)
            proto_indices = (
                self.atoms.get_array('proto_indices')
                if self.atoms.has('proto_indices')
                else np.ones(len(self.atoms), dtype=int)
            )
            symbols = cluster.get_chemical_symbols()
            proto_symbols = {}
            for idx_atom, p_idx in enumerate(proto_indices.tolist()):
                if p_idx not in proto_symbols:
                    proto_symbols[p_idx] = symbols[idx_atom]
            for ia in range(self.phagenio.nat):
                symbol = proto_symbols.get(ia + 1)
                if symbol is None:
                    continue
                try:
                    ntl = max_tl[symbol]
                except KeyError:
                    continue
                for ie in range(self.phagenio.ne):
                    tl[ia][ie] = tl[ia][ie][:ntl, :]

        needs_tl_rewrite = (
            tl_threshold_val is not None
            or max_tl is not None
            or (source_manifest is not None and 'derivation' in source_manifest)
        )
        if needs_tl_rewrite:
            self.phagenio.write_tl_file(
                os.path.join(self.tmp_folder, 'output/tmatrix.tl'))

            # Filtering changes integrity hashes, but never establishes a new producer.
            try:
                if source_manifest is not None:
                    write_derived_phagen_cache_manifest(
                        os.path.join(self.tmp_folder, 'input/input.ms'),
                        os.path.join(self.tmp_folder, 'output'),
                        source_manifest,
                        derivation,
                    )
            except (RuntimeError, OSError) as error:
                LOGGER.warning(
                    "PHAGEN table post-processing could not refresh its "
                    "verified cache: %s", error
                )
        elif hasattr(self.phagenio, 'compute_energies'):
            self.phagenio.energies = self.phagenio.compute_energies()

        # update spec extra parameters here
        self.spec_parameters.set_parameter('extra_nat', self.phagenio.nat)
        self.spec_parameters.set_parameter('extra_nlmax', self.phagenio.nlmax)



    def set_atoms(self, atoms):
        """Defines the cluster on which the calculator will work.

        :param atoms: The cluster to attach the calculator to.
        :type atoms: :py:class:`ase.Atoms`
        """
        if atoms.absorber == None:
            LOGGER.error("You must define the absorber before setting the atoms to the"
                         "calculator.")
        self.atoms = atoms
        self.phagen_parameters.set_parameter('atoms', atoms)
        self.spec_parameters.set_parameter('extra_atoms', atoms)


    def get_parameters(self):
        """Get all the defined parameters in the calculator.

        :return: A list of all parameters objects.
        :rtype: List of :py:class:`parameters.Parameter`

        """
        _ = []
        for section in ('global', 'muffintin', 'tmatrix', 'spectroscopy',
                        'source', 'detector', 'scan', 'calculation'):
            parameters = getattr(self, section + '_parameters')
            for p in parameters:
                _.append(p)
        return _

    def add_cluster_to_dset(self, dset):
        clusbuf = StringIO()
        self.atoms.info['absorber'] = self.atoms.absorber
        #self.atoms.write(clusbuf, format='xyz')
        write_xyz(clusbuf, self.atoms)
        dset.add_parameter(group='Cluster', name='cluster', value=clusbuf.getvalue(), hidden="True")

    @serialized_native
    def shutdown(self):
        """Removes the temporary folder and all its content.

        The user may whish to keep the calculation folder (see :ref:`globalparameters-folder`) so it is not removed
        at the end of the calculation. The calculation folder contains raw results from *Phagen* and *Spec* programs as
        well as their input files and configuration. It allows the program to save some time by not repeating some
        tasks (such as the Fortran code generation, building the binaries, computing things that did not changed
        between runs...).
        Calling this function at the end of the calculation will erase this calculation folder.

        .. warning::

            Calling this function will erase the produced data without prompting you for confirmation,
            so take care of explicitly saving your results in your script, by using the
            :py:func:`iodata.Data.save` method for example.

        """
        if self._inversion_extension is not None:
            self._inversion_extension.msspec_release_backend()
        LOGGER.info('Deleting temporary files...')
        if os.path.isdir(self.tmp_folder):
            rmtree(self.tmp_folder)

class _PED(_MSCALCULATOR):
    """This class creates a calculator object for PhotoElectron DIffraction
    spectroscopy.

    :param algorithm: The algorithm to use for the computation. See
        :ref:`globalparameters-algorithm` for more details about the allowed
        values and the type.

    :param polarization: The incoming light polarization (see
        :ref:`globalparameters-polarization`)

    :param dichroism: Wether to enable or not the dichroism (see
        :ref:`globalparameters-dichroism`)

    :param spinpol: Enable or disable the spin polarization in the calculation
        (see :ref:`globalparameters-spinpol`)

    :param folder: The path to the temporary folder for the calculations. See
        :ref:`globalparameters-folder`

    :param txt: The name of a file where to redirect standard output. The string
        '-' will redirect the standard output to the screen (default).
    :type txt: str

    .. note::

        This class constructor is not meant to be called directly by the user.
        Use the :py:func:`MSSPEC` to instanciate any calculator.


    """
    def __init__(self, algorithm='expansion', polarization=None, dichroism=None,
                 spinpol=False, folder='./calc', txt='-', nthreads=None,
                 blas_threads=None, backend=None, gpu_precision='refined',
                 gpu_memory_limit_mb=None, expansion_mode=None,
                 bond_cutoff=None, phagen_precision=None, phagen_backend=None):
        _MSCALCULATOR.__init__(self, spectroscopy='PED', algorithm=algorithm,
                              polarization=polarization, dichroism=dichroism,
                              spinpol=spinpol, folder=folder, txt=txt,
                              nthreads=nthreads, blas_threads=blas_threads,
                              backend=backend, gpu_precision=gpu_precision,
                              gpu_memory_limit_mb=gpu_memory_limit_mb,
                              expansion_mode=expansion_mode,
                              bond_cutoff=bond_cutoff,
                              phagen_precision=phagen_precision,
                              phagen_backend=phagen_backend)

        self.iodata = iodata.Data('PED Simulation')

    def _get_scan(self, scan_type='theta', phi=0,
                  theta=np.linspace(-70, 70, 141), level=None,
                  kinetic_energy=None, data=None,
                  malloc={}, other_parameters={}):
        LOGGER.info("Computting the %s scan...", scan_type)
        if data:
            self.iodata = data

        if kinetic_energy is None:
            # try to guess the kinetic energy
            kinetic_energy = self._guess_ke(level)

        # if still None...
        if kinetic_energy is None:
            LOGGER.error('Unable to guess the kinetic energy!')
            raise ValueError('You must define a kinetic_energy value.')

        # update the parameters
        self.scan_parameters.set_parameter('kinetic_energy', kinetic_energy)
        all_ke = self.scan_parameters.get_parameter('ke_array')
        if np.any(all_ke.value < 0):
            LOGGER.error('Source energy is not high enough or level too deep!')
            raise ValueError('Kinetic energy is < 0! ({})'.format(
                kinetic_energy))
        self.scan_parameters.set_parameter('type', scan_type)

        # make sure there is only one energy point in scatf scan
        if scan_type == 'scatf':
            assert len(all_ke) == 1, ('kinetic_energy should not be an array '
                                      'in scatf scan')


        if scan_type != 'scatf':
            self.scan_parameters.set_parameter('phi', phi)
            self.scan_parameters.set_parameter('theta', theta)

        self.spectroscopy_parameters.set_parameter('level', level)

        # It is still possible to modify any option right before runing phagen
        # and spec
        for k, v in other_parameters.items():
            grp_str, param_str = k.split('.')
            grp = getattr(self, grp_str)
            grp.set_parameter(param_str, v, force=True)

        self.get_tmatrix()
        self.run_spec(malloc)

        # Now load the data
        ndset = len(self.iodata)
        dset = self.iodata.add_dset('{} scan [{:d}]'.format(scan_type, ndset))
        for p in self.get_parameters():
            bundle = {'group': str(p.group),
                      'name': str(p.name),
                      'value': str(p.value),
                      'unit': '' if p.unit is None else str(p.unit)}
            dset.add_parameter(**bundle)
        if scan_type in ('theta', 'phi', 'energy'):
            results_fname = os.path.join(self.tmp_folder, 'output/results.dat')
            data = self.specio.load_results(results_fname)
            rows = data[0] == -1
            dset.add_columns(
                theta=data[1, rows],
                phi=data[2, rows],
                energy=data[3, rows],
                cross_section=data[5, rows],
                direct_signal=data[4, rows],
            )
        elif scan_type in ('scatf',):
            results_fname = os.path.join(self.tmp_folder, 'output/facdif1.dat')
            data = self.specio.load_facdif(results_fname)
            data = data[:, [1, 4, 5, 6, 8]].T
            _proto, _sf_real, _sf_imag, _theta, _energy = data
            _sf = _sf_real + _sf_imag * 1j
            dset.add_columns(proto_index=_proto, sf_real=np.real(_sf),
                             sf_imag=np.imag(_sf), sf_module=np.abs(_sf),
                             theta=_theta, energy=_energy)
        elif scan_type in ('theta_phi',):
            results_fname = os.path.join(self.tmp_folder, 'output/results.dat')
            data = self.specio.load_results(results_fname)
            #theta_c, phi_c = data[[2, 3], :]
            #xsec_c = data[-1, :]
            #dirsig_c = data[-2, :]

            #dset.add_columns(theta=theta_c)
            #dset.add_columns(phi=phi_c)
            #dset.add_columns(cross_section=xsec_c)
            #dset.add_columns(direct_signal=dirsig_c)
            rows = data[0] == -1
            dset.add_columns(
                theta=data[1, rows],
                phi=data[2, rows],
                energy=data[3, rows],
                cross_section=data[5, rows],
                direct_signal=data[4, rows],
            )

        # create a view
        title = ''
        for ke in all_ke.value:
            if scan_type == 'theta':
                absorber_symbol = self.atoms[self.atoms.absorber].symbol
                title = 'Polar scan of {}({}) at {:.2f} eV'.format(
                    absorber_symbol, level, ke)
                xlabel = r'Angle $\theta$($\degree$)'
                ylabel = r'Signal (a. u.)'

                view = dset.add_view("E = {:.2f} eV".format(ke), title=title,
                                     xlabel=xlabel, ylabel=ylabel)
                for angle_phi in self.scan_parameters.get_parameter(
                    'phi').value:
                    where = ("energy=={:.2f} and phi=={:.2f}"
                             "").format(ke, angle_phi)
                    legend = r'$\phi$ = {:.1f} $\degree$'.format(angle_phi)
                    view.select('theta', 'cross_section', where=where,
                                legend=legend)
            if scan_type == 'phi':
                absorber_symbol = self.atoms[self.atoms.absorber].symbol
                title = 'Azimuthal scan of {}({}) at {:.2f} eV'.format(
                    absorber_symbol, level, ke)
                xlabel = r'Angle $\phi$($\degree$)'
                ylabel = r'Signal (a. u.)'

                view = dset.add_view("E = {:.2f} eV".format(ke), title=title,
                                     xlabel=xlabel, ylabel=ylabel)
                for angle_theta in self.scan_parameters.get_parameter(
                    'theta').value:
                    where = ("energy=={:.2f} and theta=={:.2f}"
                             "").format(ke, angle_theta)
                    legend = r'$\theta$ = {:.1f} $\degree$'.format(angle_theta)
                    view.select('phi', 'cross_section', where=where,
                                legend=legend)

            if scan_type == 'theta_phi':
                absorber_symbol = self.atoms[self.atoms.absorber].symbol
                title = ('Stereographic projection of {}({}) at {:.2f} eV'
                         '').format(absorber_symbol, level, ke)
                xlabel = r'Angle $\phi$($\degree$)'
                ylabel = r'Signal (a. u.)'

                view = dset.add_view("E = {:.2f} eV".format(ke), title=title,
                                     xlabel=xlabel, ylabel=ylabel,
                                     projection='stereo', colorbar=True, autoscale=False)
                view.select('theta', 'phi', 'cross_section')


        if scan_type == 'scatf':
            for i in range(self.phagenio.nat):
                proto_index = i+1
                title = 'Scattering factor at {:.3f} eV'.format(kinetic_energy)

                mini = min(map(np.min, [dset.sf_real, dset.sf_imag, dset.sf_module]))
                maxi = max(map(np.max, [dset.sf_real, dset.sf_imag, dset.sf_module]))
                view = dset.add_view("Proto. atom #{:d}".format(proto_index),
                                     title=title, projection='polar',
                                     ylim=[mini, maxi])
                where = "proto_index=={:d}".format(proto_index)
                view.select('theta', 'sf_module', where=where,
                            legend=r'$|f(\theta)|$')
                view.select('theta', 'sf_real', where=where,
                            legend=r'$\Re(f(\theta))$')
                view.select('theta', 'sf_imag', where=where,
                            legend=r'$\Im(f(\theta))$')

        if scan_type == 'energy':
            absorber_symbol = self.atoms[self.atoms.absorber].symbol
            title = (r'Energy scan of {}({}) at $\theta$={:.2f}$\degree$ and '
                      '$\phi$={:.2f}$\degree$').format(
                     absorber_symbol, level, theta, phi)
            xlabel = r'Photoelectron kinetic energy (eV)'
            ylabel = r'Signal (a. u.)'

            view = dset.add_view("EnergyScan".format(ke), title=title,
                                 xlabel=xlabel, ylabel=ylabel)
            view.select('energy', 'cross_section')

        # save the cluster
        #clusbuf = StringIO()
        #self.atoms.info['absorber'] = self.atoms.absorber
        #self.atoms.write(clusbuf, format='xyz')
        #dset.add_parameter(group='Cluster', name='cluster', value=clusbuf.getvalue(), hidden="True")
        self.add_cluster_to_dset(dset)

        LOGGER.info('%s scan computing done!', scan_type)

        return self.iodata

    def get_potential(self, atom_index=None, data=None, units={'energy': 'eV', 'space': 'angstrom'}):
        """Computes the coulombic part of the atomic potential.

        :param atom_index: The atom indices to get the potential of, either as a list or as a single integer
        :param data: The data object to store the results to
        :param units: The units to be used. A dictionary with the keys 'energy' and 'space'
        :return: A Data object
        """
        LOGGER.info("Getting the Potential...")
        LOGGER.debug(get_call_info(inspect.currentframe()))

        _units = {'energy': 'eV', 'space': 'angstrom'}
        _units.update(units)

        if data:
            self.iodata = data

        self.run_phagen()

        filename = os.path.join(self.tmp_folder, 'output/tmatrix.tl')
        tl = self.phagenio.load_tl_file(filename)

        filename = os.path.join(self.tmp_folder, 'output/cluster.clu')
        self.phagenio.load_cluster_file(filename)

        if self.phagen_parameters.potgen in ('in'):
            filename = os.path.join(self.tmp_folder, 'output/plot/plot_vc.dat')
        else:
            filename = os.path.join(self.tmp_folder, 'output/plot/plot_v.dat')
        pot_data = self.phagenio.load_potential_file(filename)

        cluster = self.phagen_parameters.get_parameter('atoms').value

        dset = self.iodata.add_dset('Potential [{:d}]'.format(len(self.iodata)))
        r = []
        v = []
        index = np.empty((0,1), dtype=int)

        absorber_position = cluster[cluster.absorber].position
        for _pot_data in pot_data:
            # find the proto index of these data
            at_position = (_pot_data['coord'] * UREG.bohr_radius).to('angstrom').magnitude + absorber_position
            at_index = get_atom_index(cluster, *at_position)
            at_proto_index = cluster[at_index].get('proto_index')
            #values = np.asarray(_pot_data['values'])
            values = _pot_data['values']
            index = np.append(index, np.ones(values.shape[0], dtype=int) * at_proto_index)
            r = np.append(r, (values[:, 0] * UREG.bohr_radius).to(_units['space']).magnitude)
            v = np.append(v, (values[:, 1] * UREG.rydberg).to(_units['energy']).magnitude)

        dset.add_columns(distance=r, potential=v, index=index)
        view = dset.add_view('potential data', title='Potential energy of atoms',
                             xlabel='distance from atomic center [{:s}]'.format(_units['space']),
                             ylabel='energy [{:s}]'.format(_units['energy']), scale='linear',
                             autoscale=True)

        if atom_index == None:
            for i in range(pot_data[len(pot_data) - 1]['index']):
                view.select('distance', 'potential', where="index=={:d}".format(i),
                            legend="Atom index #{:d}".format(i + 1))
        else:
            for i in atom_index:
                view.select('distance', 'potential', where="index=={:d}".format(cluster[i].get('proto_index') - 1),
                            legend="Atom index #{:d}".format(i))

        return self.iodata

    def get_scattering_factors(self, level='1s', kinetic_energy=None,
                               data=None, **kwargs):
        """Computes the scattering factors of all prototypical atoms in the
        cluster.

        This function computes the real and imaginery parts of the scattering
        factor as well as its modulus for each non symetrically equivalent atom
        in the cluster. The results are stored in the *data* object if provided
        as a parameter.

        :param level: The electronic level. See :ref:`pedparameters-level`.
        :param kinetic_energy: see :ref:`scanparameters-kinetic_energy`.
        :param data: a :py:class:`iodata.Data` object to append the results to
            or None.

        :returns: The modified :py:class:`iodata.Data` object passed as an
            argument or a new :py:class:`iodata.Data` object.

        """
        data = self._get_scan(scan_type='scatf', level=level, data=data,
                              kinetic_energy=kinetic_energy, **kwargs)
        return data

    def get_theta_scan(self, phi=0, theta=np.linspace(-70, 70, 141),
                       level=None, kinetic_energy=None, data=None, **kwargs):
        """Computes a polar scan of the emitted photoelectrons.

        :param phi: The azimuthal angle in degrees. See
            :ref:`scanparameters-phi`.
        :param theta: All the values of the polar angle to be computed. See
            :ref:`scanparameters-theta`.
        :param level: The electronic level. See :ref:`pedparameters-level`.
        :param kinetic_energy: see :ref:`scanparameters-kinetic_energy`.
        :param data: a :py:class:`iodata.Data` object to append the results to
            or None.

        :returns: The modified :py:class:`iodata.Data` object passed as an
            argument or a new :py:class:`iodata.Data` object.

        """
        data = self._get_scan(scan_type='theta', level=level, theta=theta,
                              phi=phi, kinetic_energy=kinetic_energy,
                              data=data, **kwargs)
        return data

    def get_phi_scan(self, phi=np.linspace(0, 359, 359), theta=0,
                     level=None, kinetic_energy=None, data=None, **kwargs):
        """Computes an azimuthal scan of the emitted photoelectrons.

        :param phi: All the values of the azimuthal angle to be computed. See
            :ref:`scanparameters-phi`.
        :param theta: The polar angle in degrees. See
            :ref:`scanparameters-theta`.
        :param level: The electronic level. See :ref:`pedparameters-level`.
        :param kinetic_energy: see :ref:`scanparameters-kinetic_energy`.
        :param data: a :py:class:`iodata.Data` object to append the results to
            or None.

        :returns: The modified :py:class:`iodata.Data` object passed as an
            argument or a new :py:class:`iodata.Data` object.

        """
        data = self._get_scan(scan_type='phi', level=level, theta=theta,
                              phi=phi, kinetic_energy=kinetic_energy,
                              data=data, **kwargs)
        return data

    def get_theta_phi_scan(self, phi=np.linspace(0, 360),
                           theta=np.linspace(0, 90, 45), level=None,
                           kinetic_energy=None, data=None, **kwargs):
        """Computes a stereographic scan of the emitted photoelectrons.

        The azimuth ranges from 0 to 360° and the polar angle ranges from 0 to
        90°.

        :param level: The electronic level. See :ref:`pedparameters-level`.
        :param kinetic_energy: see :ref:`scanparameters-kinetic_energy`.
        :param data: a :py:class:`iodata.Data` object to append the results to
            or None.

        :returns: The modified :py:class:`iodata.Data` object passed as an
            argument or a new :py:class:`iodata.Data` object.

        """
        data = self._get_scan(scan_type='theta_phi', level=level, theta=theta,
                              phi=phi, kinetic_energy=kinetic_energy, data=data,
                              **kwargs)
        return data

    def get_energy_scan(self, phi=0, theta=0,
                        level=None, kinetic_energy=None, data=None, **kwargs):
        """Computes an energy scan of the emitted photoelectrons.

        :param phi: All the values of the azimuthal angle to be computed. See
            :ref:`scanparameters-phi`.
        :param theta: The polar angle in degrees. See
            :ref:`scanparameters-theta`.
        :param level: The electronic level. See :ref:`pedparameters-level`.
        :param kinetic_energy: see :ref:`scanparameters-kinetic_energy`.
        :param data: a :py:class:`iodata.Data` object to append the results to
            or None.

        :returns: The modified :py:class:`iodata.Data` object passed as an
            argument or a new :py:class:`iodata.Data` object.

        """
        data = self._get_scan(scan_type='energy', level=level, theta=theta,
                              phi=phi, kinetic_energy=kinetic_energy,
                              data=data, **kwargs)
        return data


class _EIG(_MSCALCULATOR):
    """
    .. note::

        This class constructor is not meant to be called directly by the user.
        Use the :py:func:`MSSPEC` to instanciate any calculator.

    """
    def __init__(self, algorithm='inversion', polarization=None, dichroism=None,
                 spinpol=False, folder='./calc', txt='-', nthreads=1,
                 blas_threads=None, backend=None, gpu_precision='refined',
                 gpu_memory_limit_mb=None, phagen_precision=None,
                 phagen_backend=None):
        _MSCALCULATOR.__init__(self, spectroscopy='EIG', algorithm=algorithm,
                               polarization=polarization, dichroism=dichroism,
                               spinpol=spinpol, folder=folder, txt=txt,
                               nthreads=nthreads, blas_threads=blas_threads,
                              backend=backend, gpu_precision=gpu_precision,
                              gpu_memory_limit_mb=gpu_memory_limit_mb,
                              phagen_precision=phagen_precision,
                              phagen_backend=phagen_backend)
        if algorithm not in ('inversion', 'power'):
            LOGGER.error("Only the 'inversion' or the 'power' algorithms "
                         "are supported in EIG spectroscopy mode")
            exit(1)
        self.iodata = iodata.Data('EIG Simulation')
        # ensure no core-hole is created by using the "led" (LEED) mode
        # of Phagen
        self.phagen_parameters.calctype = "led"


    def get_eigen_values(self, kinetic_energy, data=None):
        LOGGER.info("Computting the eigen values...")
        if data:
            self.iodata = data

        # update the parameters
        self.scan_parameters.set_parameter('kinetic_energy', kinetic_energy)
        all_ke = self.scan_parameters.get_parameter('ke_array').value
        if np.any(all_ke < 0):
            LOGGER.error('Source energy is not high enough or level too deep!')
            raise ValueError('Kinetic energy is < 0! ({})'.format(
                kinetic_energy))

        # ensure that if the alogorithm is 'inversion' the IPWM must be set to 0
        if self.global_parameters.algorithm.lower() == 'inversion':
            self.spec_parameters.eigval_ipwm = 0

        self.get_tmatrix()
        self.run_spec()

        # Now create a dataset
        ndset = len(self.iodata)
        dset = self.iodata.add_dset('Eigen values calculation [{:d}]'.format(ndset))
        for p in self.get_parameters():
            bundle = {'group': str(p.group),
                      'name': str(p.name),
                      'value': str(p.value),
                      'unit': '' if p.unit is None else str(p.unit)}
            dset.add_parameter(**bundle)

        results_fname = os.path.join(self.tmp_folder, 'output/results.dat')
        data = self.specio.load_results(results_fname)

        energy, spec_rad = data
        dset.add_columns(energy=energy, spectral_radius=spec_rad)

        # create a view
        title = 'Spectral radii versus kinetic energy'
        xlabel = r'Kinetic energy (eV)'
        ylabel = r'Spectral radius'
        view = dset.add_view("Spectral radius", title=title, xlabel=xlabel, ylabel=ylabel,
                             marker='o')
        view.select('energy', 'spectral_radius')

        # add the cluster to the dataset
        self.add_cluster_to_dset(dset)


        return self.iodata


def MSSPEC(spectroscopy='PED', **kwargs):
    """ The MsSpec calculator constructor.

    Instanciates a calculator for the given spectroscopy.

    :param spectroscopy: See :ref:`globalparameters-spectroscopy`.
    :param kwargs: Spectroscopy-specific keywords. ``blas_threads`` optionally
        sets the process-wide OpenBLAS thread count during the native
        calculation, then restores its prior value. It must be a positive
        integer or ``None`` (the default, which preserves the backend setting).
    PED inversion accepts ``backend='cpu'``, ``'gpu'`` or ``'auto'``.
    ``None`` preserves explicit legacy GPU flags, otherwise selects auto.
    Auto uses CPU below matrix order 4096 and when GPU preflight fails.
    ``gpu_precision='refined'`` enables residual checks/refinement; ``'fast'``
    requests the native condition-guarded fast path. ``gpu_memory_limit_mb``
    is an optional positive integer preflight budget, not an allocation cap.
    Explicit GPU requests raise ``GPUBackendError`` if unavailable or if the
    native solver falls back to CPU.
    PED series expansion also accepts unambiguous ``expansion_*`` presets in
    ``algorithm=...`` for ``spectroscopy='PED'`` (while ``'inversion'``,
    ``'inversion_cpu'``, and ``'inversion_gpu'`` select dense LU matrix
    inversion):
    ``'expansion_enumeration'`` (legacy path enumeration),
    ``'expansion_unfactorised_cpu'`` / ``'expansion_unfactorised'``
    (unfactorised O(N^3) triple-table DP), ``'expansion_factorised_cpu'``
    (full-cluster O(N^2 K) CPU), ``'expansion_factorised_gpu'`` (full-cluster
    O(N^2 K) GPU), ``'expansion_factorised_sparse_cpu'`` (sparse O(N Z K) CPU,
    default ``bond_cutoff=10.0`` A), ``'expansion_factorised_sparse_gpu'``
    (sparse O(N Z K) GPU, default ``bond_cutoff=10.0`` A), as well as
    auto-dispatching ``'expansion'``, ``'expansion_factorised'``, and
    ``'expansion_factorised_sparse'``. Parameter overrides
    ``backend='cpu'|'gpu'|'auto'|'hybrid'``, ``phagen_backend='cpu'|'gpu'|'auto'|'hybrid'``,
    ``phagen_precision='double'|'mixed'|'single'``,
    ``expansion_mode='factorised'|'factorised_full'|'factorised_sparse'|'unfactorised'|'enumeration'``,
    ``bond_cutoff`` (sparse neighbor cutoff in Angstroms, or ``0``/``None``
    for full-cluster all-pairs), ``nthreads``, and ``gpu_memory_limit_mb`` are
    also supported, and ``expansion_mode`` / ``bond_cutoff`` can be set on
    ``calc.calculation_parameters``. When ``phagen_backend='hybrid'`` (or
    ``backend='hybrid'`` / ``'cpu+gpu'``), PHAGEN co-executes across CPU threads
    and GPU simultaneously via dynamic two-ended work stealing (while PED
    expansion/inversion uses ``gpu``).
    Native calculations are serialized within one process because Fortran units
    and configuration are process-wide.

    :returns: A :py:class:`calculator._MSCALCULATOR` object.
    """
    module = sys.modules[__name__]
    cls = getattr(module, '_' + spectroscopy)
    return cls(**kwargs)


class RFACTOR(object):
    def __init__(self, folder='./rfc'):
        self.iodata = iodata.Data('R-Factor analysis')
        self.folder = folder
        self._params = CompCurveParameters()
        self.general_parameters = CompCurveGeneralParameters(
            self._params)
        self.io = CompCurveIO(self._params)

        # prepare the working area
        if not os.path.exists(self.folder):
            os.makedirs(self.folder)
            os.makedirs(os.path.join(self.folder, 'rfc'))
            os.makedirs(os.path.join(self.folder, 'exp/div'))
            os.makedirs(os.path.join(self.folder, 'calc/div'))
            os.makedirs(os.path.join(self.folder, 'plot'))

        # store the r-factor analysis results
        # self.variables = {'variable0_name': [value0, value1, ...],
        #                   'variable1_name': [value0, value1, ...],
        #                   ...}
        self.variables = {}
        # self.rfc = [[rf0_0, rf0_1, ... , rf0_11],    <-- run 0
        #             [rf1_0, rf1_1, ... , rf1_11],    <-- run 1
        #             ............................,
        #             [rfn_0, rfn_1, ... , rfn_11]]    <-- run n
        self.rfc = []

        # The x and y array to compare to
        self.xref = self.yref = [0,]

        # The index of the best value
        self.index = 0

        # The best values as a dictionary
        self.best_values = {}

        # The number of calculation files in the stack. This counter is
        # inremented each time calculation is run
        self.stack_count = 0

        # initialize all parameters with defaults values
        self.logger = logging.getLogger("RFACTOR")
        self.logger.info("Set default values =========================================")
        for p in (list(self.general_parameters)):
            p.set(p.default)
        self.logger.info("End of default values ======================================")
        #exit()


    def set_references(self, X, Y):
        self.xref = X
        self.yref = Y

    def run(self, *args, data=None, **kwargs):
        # Get the data object if provided
        #data = kwargs.pop('data', None)
        if data:
            assert isinstance(data, iodata.Data), ("Unsupported type for data"
                                                   "keyword.")
            self.iodata = data

        # Move to the working folder
        cwd = os.getcwd()
        os.chdir(self.folder)
        # Write the reference data
        np.savetxt('exp/experiment.txt', np.transpose([self.xref, self.yref]))

        # Write all the input calculation files
        # Number of input files
        noif = int(len(args)/2)
        for i in range(noif):
            X, Y = args[2*i], args[2*i+1]
            fname = os.path.join('calc',
                                 'calculation{:d}.txt'.format(self.stack_count))
            # And save to the working space
            np.savetxt(fname, np.transpose([X, Y]))
            self.stack_count += 1

        # Update the list of input calculation files
        self._params.calc_filename = []
        for i in range(self.stack_count):
            fname = os.path.join('calc', 'calculation{:d}.txt'.format(i))
            self._params.calc_filename.append(fname)

        # Write the input file
        self.io.write_input_file('comp_curves.dat')
        # And finally run
        _comp_curves.run()

        #######################################################################
        # Load the results
        #######################################################################
        self.rfc = []
        for i in range(self.stack_count):
            # Read results files and get the R-Factors, exp data and calc
            # data for file index 'i'
            rfc, exp_data, calc_data = self.io.load_results(index=i)
            # Update the list of R-Factors results
            self.rfc.append(rfc)
        # Update the variables values
        for i in range(noif):
            for k,v in kwargs.items():
                try:
                    vi = v[i]
                except (IndexError, TypeError) as err:
                    vi = v
                try:
                    self.variables[k].append(vi)
                except KeyError as err:
                    self.variables[k] = [vi,]

        #######################################################################
        # Analysis
        #######################################################################
        rfc = np.array(self.rfc)
        # Get the index of the minimum for each R-Factor (each column)
        all_min = np.argmin(rfc, axis=0)
        # Iterate over each run and get the number of R-Factors that are min
        # for this set
        all_counts = np.zeros(self.stack_count, dtype=int)
        for i in range(self.stack_count):
            all_counts[i] = len(np.where(all_min==i)[0])

        # The best set of variables (ie the run index) is the one with the
        # highest number of counts:
        self.index = np.argmax(all_counts)

        # Update the "best values" dict
        self.best_values = {k:self.variables[k][self.index] for k in
                            self.variables.keys()}

        # with np.printoptions(precision=6, linewidth=300, threshold=200):
            # print('rfc: ')
            # print(rfc)
            # print('all_min: ', all_min)
            # print('all_counts: ', all_counts)
            # print('variables: ', self.variables)

        #######################################################################
        # Store values
        #######################################################################
        # Three datasets will be created or existing ones will be reused if
        # any.
        dset_values_title = "CurveComparison Values"
        dset_results_title = "CurveComparison Results"
        dset_rfc_title = "CurveComparison R-Factors"

        # Create (or re-create) the datasets
        dset_values = self.iodata.add_dset(dset_values_title, overwrite=True)
        dset_values.add_columns(x=[], yref=[])
        view_values = dset_values.add_view("Comparison", xlabel="X", ylabel="Y",
                                           autoscale=True, overwrite=True)

        dset_results = self.iodata.add_dset(dset_results_title, overwrite=True)
        dset_results.add_columns(variable_set=list(range(self.stack_count)),
                                 counts=all_counts.copy())
        dset_results.add_columns(**self.variables)
        view_results = dset_results.add_view("R-Factor analysis",
                                             xlabel="variable set number",
                                             ylabel="counts",
                                             title=("Number of R-Factors "
                                                    "minima for each set of "
                                                    "variables"))

        dset_rfc = self.iodata.add_dset(dset_rfc_title, overwrite=True)
        dset_rfc.add_columns(rfactor_number=list(range(12)))
        view_rfc = dset_rfc.add_view("R-Factor results", xlabel="R-Factor #",
                                     ylabel="R-Factor value",
                                     title="", autoscale=True, marker="s")

        for i in range(self.stack_count):
            rfc, exp_data, calc_data = self.io.load_results(index=i)
            # Store the experimental data
            dset_values.x, dset_values.yref = exp_data.T
            # Append the calculated values
            ycalc = calc_data[:,1]
            dset_values.add_columns(**{"calc{:d}".format(i): ycalc})
            dset_rfc.add_columns(**{'variable_set{:d}'.format(i): rfc})

        # Plot the curves
        view_values.select('x', 'yref', legend='Reference values')
        title = ''
        for k,v in self.best_values.items():
            title += '{}={} '.format(k, v)
        view_values.select('x', "calc{:d}".format(self.index),
                           legend="Best calculated values")
        view_values.set_plot_options(title=title)

        view_results.select('counts')

        for i in range(self.stack_count):
            view_rfc.select('rfactor_number', 'variable_set{:d}'.format(i),
                            legend="variables set #{:d}".format(i))
        # Save the parameters
        for p in self.get_parameters():
            bundle = {'group': str(p.group),
                      'name': str(p.name),
                      'value': str(p.value),
                      'unit': '' if p.unit is None else str(p.unit)}
            dset_results.add_parameter(**bundle)

        # Move back to the initial folder
        os.chdir(cwd)
        # And return the Data object
        return self.iodata

    def get_parameters(self):
        """Get all the defined parameters in the calculator.

        :return: A list of all parameters objects.
        :rtype: List of :py:class:`parameters.Parameter`

        """
        _ = []
        for section in ('general', ):
            parameters = getattr(self, section + '_parameters')
            for p in parameters:
                _.append(p)
        return _



if __name__ == "__main__":
    pass
