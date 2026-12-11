const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { test } = require('node:test');
const { runInNewContext } = require('node:vm');

function startViewer() {
    const frames = [];
    let camera;
    const gl = new Proxy({
        getShaderParameter: () => true,
        getProgramParameter: () => true,
        getUniformLocation: (_, name) => name,
        uniform2f: (name, x, y) => {
            if (name === 'u_mouse') camera = [x, y];
        },
    }, { get: (target, key) => target[key] ?? (() => ({})) });
    const canvas = new EventTarget();
    Object.assign(canvas, { getContext: () => gl, clientWidth: 800, clientHeight: 600 });
    const window = new EventTarget();
    const psi = Object.assign(new EventTarget(), { value: '0' });
    const controls = {
        'webgl-canvas': canvas,
        'slider-psi': psi,
        'slider-slice': Object.assign(new EventTarget(), { value: '0' }),
        'val-psi': {},
        'val-slice': {},
        'select-color': { value: 'curvature' },
        'hud-sigma': {},
    };
    runInNewContext(readFileSync(join(__dirname, '../../web/js/app.js'), 'utf8'), {
        document: { getElementById: (id) => controls[id] ?? null },
        window,
        console,
        requestAnimationFrame: (callback) => frames.push(callback),
    });

    function emit(target, type, props = {}) {
        const event = Object.assign(new Event(type), props);
        target.dispatchEvent(event);
        // Relay the canvas/control events that naturally bubble to window.
        if (target !== window) window.dispatchEvent(event);
    }
    return {
        canvas, window, psi, emit,
        draw() { frames.shift()(0); return camera; },
        drag() { emit(window, 'mousemove', { movementX: 20, movementY: 0, buttons: 1 }); },
    };
}

test('scrubbing the manifold slider does not rotate the canvas camera', () => {
    const view = startViewer();
    const original = view.draw();
    view.emit(view.psi, 'mousedown', { button: 0 });
    view.psi.value = '1';
    view.emit(view.psi, 'input');
    view.drag();
    assert.deepEqual(view.draw(), original);
});

test('only a primary canvas drag rotates, and losing focus cancels it', () => {
    const view = startViewer();
    const original = view.draw();
    view.emit(view.canvas, 'mousedown', { button: 2 });
    view.emit(view.window, 'mousemove', { movementX: 20, movementY: 0, buttons: 2 });
    assert.deepEqual(view.draw(), original);
    view.emit(view.canvas, 'mousedown', { button: 0 });
    view.drag();
    assert.deepEqual(view.draw(), [0.6, 0.2]);
    view.emit(view.window, 'blur');
    view.drag();
    assert.deepEqual(view.draw(), [0.6, 0.2]);
});
